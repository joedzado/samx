//! A small CRAM container and block reader for `cram-size`: ITF8/LTF8 numbers, container headers,
//! block headers and the first bytes of block payloads. Data blocks are never decompressed; they
//! are skipped (seeked over when the input is a regular file). Consumption counts follow htslib's
//! `hread`/`hgetc` exactly, because `Total file size` is `htell` after the last read, including
//! the bytes a failed read swallowed.

use std::fmt;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};

/// htslib's log lines (`[E::func] msg`, `[W::func] msg`) on stderr, as `hts_log` prints them at
/// `hts_verbose` = `level` (errors from 1, warnings from 3; 0 is silent).
#[derive(Clone, Copy)]
pub struct Log {
    pub level: i32,
}

impl Log {
    /// `kind` is `b'E'` or `b'W'`.
    pub fn line(self, kind: u8, func: &str, msg: &[u8]) {
        if self.level < if kind == b'E' { 1 } else { 3 } {
            return;
        }
        let mut e = io::stderr().lock();
        let _ = e.write_all(&[b'[', kind, b':', b':']);
        let _ = e.write_all(func.as_bytes());
        let _ = e.write_all(b"] ");
        let _ = e.write_all(msg);
        let _ = e.write_all(b"\n");
    }
    pub fn e(self, func: &str, msg: fmt::Arguments) {
        if self.level >= 1 {
            self.line(b'E', func, msg.to_string().as_bytes());
        }
    }
    pub fn w(self, func: &str, msg: fmt::Arguments) {
        if self.level >= 3 {
            self.line(b'W', func, msg.to_string().as_bytes());
        }
    }
}

/// Where bytes come from. `skip` returns how many bytes it managed to skip (fewer than asked only
/// at the end of the input).
pub trait Source {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize>;
    fn skip(&mut self, n: u64) -> u64;
    /// Seeking is cheaper than reading through for long skips.
    fn seekable(&self) -> bool {
        false
    }
}

/// A regular file of known length.
pub struct FileSrc {
    f: File,
    off: u64,
    len: u64,
}

impl FileSrc {
    pub fn new(f: File, len: u64) -> Self {
        FileSrc { f, off: 0, len }
    }
}

impl Source for FileSrc {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.f.read(buf)?;
        self.off += n as u64;
        Ok(n)
    }
    fn skip(&mut self, n: u64) -> u64 {
        let k = n.min(self.len.saturating_sub(self.off));
        if k > 0 && self.f.seek(SeekFrom::Current(k as i64)).is_err() {
            return 0;
        }
        self.off += k;
        k
    }
    fn seekable(&self) -> bool {
        true
    }
}

/// Any reader (stdin, pipes): skipping reads and discards.
pub struct StreamSrc<R: Read>(pub R);

impl<R: Read> Source for StreamSrc<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.0.read(buf)
    }
    fn skip(&mut self, n: u64) -> u64 {
        let mut sink = [0u8; 1 << 16];
        let mut left = n;
        while left > 0 {
            let want = left.min(sink.len() as u64) as usize;
            match self.0.read(&mut sink[..want]) {
                Ok(0) => break,
                Ok(k) => left -= k as u64,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(_) => break,
            }
        }
        n - left
    }
}

/// In-memory input (fuzzing, tests).
pub struct SliceSrc<'a> {
    d: &'a [u8],
    p: usize,
}

impl<'a> SliceSrc<'a> {
    pub fn new(d: &'a [u8]) -> Self {
        SliceSrc { d, p: 0 }
    }
}

impl Source for SliceSrc<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = buf.len().min(self.d.len() - self.p);
        buf[..n].copy_from_slice(&self.d[self.p..self.p + n]);
        self.p += n;
        Ok(n)
    }
    fn skip(&mut self, n: u64) -> u64 {
        let k = n.min((self.d.len() - self.p) as u64);
        self.p += k as usize;
        k
    }
    fn seekable(&self) -> bool {
        true
    }
}

const BUF: usize = 1 << 16;
/// Skips shorter than this are read through, longer ones seek (when the source can).
const SEEK_MIN: u64 = 1 << 13;
/// Read size right after a seek: block headers are tiny, so read little until reading sequentially.
const AFTER_SEEK: usize = 4096;

pub struct Reader<S: Source> {
    src: S,
    buf: Box<[u8]>,
    s: usize,
    e: usize,
    /// Bytes consumed so far (`htell`).
    pos: u64,
    want: usize,
    /// Raw bytes of the numbers read since the last `clear_raw` (CRC input).
    raw: Vec<u8>,
    pub check_crc: bool,
    /// Silence the diagnostics on stderr (fuzzing).
    pub quiet: bool,
    /// `hts_verbose` (`--verbosity`) for htslib's log lines.
    pub verbosity: i32,
    /// `fd->eof`: 1 at the expected end, 2 when the input ended without the EOF container.
    pub eof: u8,
    /// `fd->empty_container`: the last container read was the EOF marker.
    empty_container: bool,
}

const ITF8_EXTRA: [usize; 16] = [0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 4];

impl<S: Source> Reader<S> {
    pub fn new(src: S) -> Self {
        Reader {
            src,
            buf: vec![0u8; BUF].into_boxed_slice(),
            s: 0,
            e: 0,
            pos: 0,
            want: BUF,
            raw: Vec::new(),
            check_crc: true,
            quiet: false,
            verbosity: 3,
            eof: 1,
            empty_container: false,
        }
    }

    pub fn with_verbosity(mut self, v: i32) -> Self {
        self.verbosity = v;
        self
    }

    pub fn log(&self) -> Log {
        Log {
            level: if self.quiet { 0 } else { self.verbosity },
        }
    }

    /// `hpeek`: up to `n` bytes from the start of the input without consuming them (only before
    /// anything has been read).
    pub fn peek(&mut self, n: usize) -> io::Result<&[u8]> {
        let n = n.min(BUF);
        while self.e < n {
            match self.src.read(&mut self.buf[self.e..n]) {
                Ok(0) => break,
                Ok(k) => self.e += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(&self.buf[self.s..self.e])
    }

    pub fn pos(&self) -> u64 {
        self.pos
    }

    fn fill(&mut self) -> bool {
        if self.s < self.e {
            return true;
        }
        self.s = 0;
        self.e = 0;
        let w = self.want.clamp(1, BUF);
        loop {
            match self.src.read(&mut self.buf[..w]) {
                Ok(0) => return false,
                Ok(n) => {
                    self.e = n;
                    self.want = (self.want * 2).min(BUF);
                    return true;
                }
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(_) => return false,
            }
        }
    }

    /// `hgetc`
    pub fn byte(&mut self) -> Option<u8> {
        if !self.fill() {
            return None;
        }
        let b = self.buf[self.s];
        self.s += 1;
        self.pos += 1;
        Some(b)
    }

    /// `hread` of exactly `out.len()` bytes; a short read still consumes what there was.
    pub fn read_exact(&mut self, out: &mut [u8]) -> bool {
        let mut done = 0;
        while done < out.len() {
            if self.s == self.e && out.len() - done >= BUF {
                match self.src.read(&mut out[done..]) {
                    Ok(0) => return false,
                    Ok(n) => {
                        done += n;
                        self.pos += n as u64;
                    }
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(_) => return false,
                }
                continue;
            }
            if !self.fill() {
                return false;
            }
            let n = (self.e - self.s).min(out.len() - done);
            out[done..done + n].copy_from_slice(&self.buf[self.s..self.s + n]);
            self.s += n;
            self.pos += n as u64;
            done += n;
        }
        true
    }

    /// `hread` of `n` bytes into a vector, growing it as data arrives so that a huge claimed size
    /// on a short input costs nothing.
    pub fn read_vec(&mut self, n: usize) -> Option<Vec<u8>> {
        let mut v = Vec::new();
        while v.len() < n {
            let k = (n - v.len()).min(1 << 20);
            let at = v.len();
            v.resize(at + k, 0);
            if !self.read_exact(&mut v[at..]) {
                return None;
            }
        }
        Some(v)
    }

    /// Consume `n` bytes without looking at them.
    pub fn skip(&mut self, n: u64) -> bool {
        let have = (self.e - self.s) as u64;
        let k = have.min(n);
        self.s += k as usize;
        self.pos += k;
        let mut left = n - k;
        if left == 0 {
            return true;
        }
        if left >= SEEK_MIN && self.src.seekable() {
            let got = self.src.skip(left);
            self.pos += got;
            self.want = AFTER_SEEK;
            return got == left;
        }
        // Read through (also the non-seekable case).
        while left > 0 {
            if !self.fill() {
                return false;
            }
            let k = ((self.e - self.s) as u64).min(left);
            self.s += k as usize;
            self.pos += k;
            left -= k;
        }
        true
    }

    // ----- numbers (htslib `itf8_decode_crc`, `ltf8_decode_crc`, `int32_decode`)

    pub fn clear_raw(&mut self) {
        self.raw.clear();
    }

    pub fn itf8(&mut self) -> Option<i32> {
        let b0 = self.byte()?;
        let n = ITF8_EXTRA[(b0 >> 4) as usize];
        let mut c = [0u8; 5];
        c[0] = b0;
        if n > 0 && !self.read_exact(&mut c[1..=n]) {
            return None;
        }
        self.raw.extend_from_slice(&c[..=n]);
        let v = |i: usize| c[i] as u32;
        Some(match n {
            0 => b0 as i32,
            1 => (((v(0) & 0x3f) << 8) | v(1)) as i32,
            2 => (((v(0) & 0x1f) << 16) | (v(1) << 8) | v(2)) as i32,
            3 => (((v(0) & 0x0f) << 24) | (v(1) << 16) | (v(2) << 8) | v(3)) as i32,
            _ => {
                let u = (v(0) & 0x0f) << 8 | v(1);
                let u = (u << 8) | v(2);
                let u = (u << 8) | v(3);
                ((u << 4) | (v(4) & 0x0f)) as i32
            }
        })
    }

    pub fn ltf8(&mut self) -> Option<i64> {
        let b0 = self.byte()?;
        let n = b0.leading_ones() as usize; // extra bytes: 0..=8
        let mut c = [0u8; 9];
        c[0] = b0;
        if n > 0 && !self.read_exact(&mut c[1..=n]) {
            return None;
        }
        self.raw.extend_from_slice(&c[..=n]);
        let mut u: u64 = if n >= 7 { 0 } else { (b0 as u64) & (0x7f >> n) };
        for &x in &c[1..=n] {
            u = (u << 8) | x as u64;
        }
        Some(u as i64)
    }

    /// Little-endian 32-bit (`int32_decode`).
    pub fn i32le(&mut self) -> Option<i32> {
        let mut b = [0u8; 4];
        if !self.read_exact(&mut b) {
            return None;
        }
        self.raw.extend_from_slice(&b);
        Some(i32::from_le_bytes(b))
    }
}

pub fn crc32(parts: &[&[u8]]) -> u32 {
    let mut c = flate2::Crc::new();
    for p in parts {
        c.update(p);
    }
    c.sum()
}

// ----- in-memory numbers (htslib `safe_itf8_get`, `safe_ltf8_get`)

/// ITF8 from `d[*cp..]`. On error returns 0, leaves `cp` alone and sets `err`.
pub fn get32(d: &[u8], cp: &mut usize, err: &mut bool) -> i32 {
    let Some(&b0) = d.get(*cp) else {
        *err = true;
        return 0;
    };
    let n = ITF8_EXTRA[(b0 >> 4) as usize];
    if d.len() - *cp < n + 1 {
        *err = true;
        return 0;
    }
    let c = &d[*cp..=*cp + n];
    let v = |i: usize| c[i] as u32;
    *cp += n + 1;
    match n {
        0 => b0 as i32,
        1 => (((v(0) & 0x3f) << 8) | v(1)) as i32,
        2 => (((v(0) & 0x1f) << 16) | (v(1) << 8) | v(2)) as i32,
        3 => (((v(0) & 0x0f) << 24) | (v(1) << 16) | (v(2) << 8) | v(3)) as i32,
        _ => {
            let u = (v(0) & 0x0f) << 8 | v(1);
            let u = (u << 8) | v(2);
            let u = (u << 8) | v(3);
            ((u << 4) | (v(4) & 0x0f)) as i32
        }
    }
}

/// LTF8 from `d[*cp..]`, same error behaviour as `get32`.
pub fn get64(d: &[u8], cp: &mut usize, err: &mut bool) -> i64 {
    let Some(&b0) = d.get(*cp) else {
        *err = true;
        return 0;
    };
    let n = b0.leading_ones() as usize;
    if d.len() - *cp < n + 1 {
        *err = true;
        return 0;
    }
    let mut u: u64 = if n >= 7 { 0 } else { (b0 as u64) & (0x7f >> n) };
    for &x in &d[*cp + 1..=*cp + n] {
        u = (u << 8) | x as u64;
    }
    *cp += n + 1;
    u as i64
}

// ----- containers and blocks

pub struct Container {
    pub length: i32,
    pub ref_seq_id: i32,
    pub ref_seq_start: i32,
    pub num_records: i32,
    pub num_bases: i64,
    pub num_blocks: i32,
    pub num_landmarks: i32,
}

impl Container {
    /// The EOF marker container.
    pub fn is_empty_marker(&self) -> bool {
        self.num_records == 0 && self.ref_seq_id == -1 && self.ref_seq_start == 0x454f46
    }
}

pub struct BlockHead {
    pub method: u8,
    pub ctype: u8,
    pub cid: i32,
    pub csize: i32,
    pub usize_: i32,
    /// The header bytes as stored, for the CRC.
    hdr: [u8; 17],
    hl: usize,
}

impl BlockHead {
    /// Number of payload bytes in the file.
    fn body(&self) -> usize {
        if self.method == 0 {
            self.usize_
        } else {
            self.csize
        }
        .max(0) as usize
    }
}

pub struct Block {
    pub head: BlockHead,
    pub data: Vec<u8>,
    /// Stored CRC32 (CRAM 3+).
    pub crc: u32,
}

impl Block {
    /// `cram_uncompress_block`: checks the CRC (CRAM 3+, when `check`), then inflates. `None` is
    /// failure (also for methods this reader does not decode).
    pub fn uncompress(&self, major: u8, check: bool, log: Log) -> Option<Vec<u8>> {
        let h = &self.head;
        if major >= 3 && check && crc32(&[&h.hdr[..h.hl], &self.data]) != self.crc {
            log.e("cram_uncompress_block", format_args!("Block CRC32 failure"));
            return None;
        }
        if h.usize_ == 0 {
            return Some(Vec::new());
        }
        match h.method {
            0 => Some(self.data.clone()),
            1 => {
                let n = h.usize_ as usize;
                if n / 2048 > h.csize as usize {
                    log.e(
                        "cram_uncompress_block",
                        format_args!("GZIP cram block has impossibly large compression ratio"),
                    );
                    return None;
                }
                match inflate(&self.data, n) {
                    Ok(v) => Some(v),
                    Err(Some(code)) => {
                        log.e(
                            "zlib_mem_inflate",
                            format_args!("Inflate operation failed: {code}"),
                        );
                        None
                    }
                    Err(None) => None,
                }
            }
            _ => None,
        }
    }
}

/// htslib's `zlib_mem_inflate` (libdeflate's `libdeflate_gzip_decompress`): a gzip stream that
/// must produce exactly `n` bytes. `Err(Some(code))` is a libdeflate failure (1 bad data, 3 more
/// output than `n`), `Err(None)` a short output (no message).
fn inflate(src: &[u8], n: usize) -> Result<Vec<u8>, Option<i32>> {
    use flate2::read::GzDecoder;
    if src.len() < 2 || src[0] != 0x1f || src[1] != 0x8b {
        return Err(Some(1));
    }
    let mut out = Vec::new();
    let r = GzDecoder::new(src).take(n as u64 + 1).read_to_end(&mut out);
    if out.len() > n {
        return Err(Some(3));
    }
    if r.is_err() {
        return Err(Some(1));
    }
    if out.len() < n {
        return Err(None);
    }
    Ok(out)
}

impl<S: Source> Reader<S> {
    /// Container header (`cram_read_container`); `None` when it cannot be read, which the callers
    /// treat as the end of the file.
    pub fn container(&mut self, major: u8, minor: u8) -> Option<Container> {
        self.clear_raw();
        self.eof = 0;
        // The input ends where a container would start: expected after the EOF container (and
        // in CRAM 2.0, which has none).
        let ended = |rd: &mut Self| {
            rd.eof = if (major == 2 && minor == 0) || rd.empty_container {
                1
            } else {
                2
            };
        };
        let length = if major == 1 {
            match self.itf8() {
                Some(v) => v,
                None => {
                    ended(self);
                    return None;
                }
            }
        } else if major < 4 {
            match self.i32le() {
                Some(v) => v,
                None => {
                    ended(self);
                    return None;
                }
            }
        } else {
            0
        };
        let ref_seq_id = self.itf8()?;
        let ref_seq_start = self.itf8()?;
        let _ref_seq_span = self.itf8()?;
        let num_records = self.itf8()?;
        let mut num_bases = 0;
        if major != 1 {
            if major >= 3 {
                self.ltf8()?;
            } else {
                self.itf8()?;
            }
            num_bases = self.ltf8()?;
        }
        let num_blocks = self.itf8()?;
        let num_landmarks = self.itf8()?;
        if !(0..=1_000_000).contains(&num_landmarks) {
            return None;
        }
        for _ in 0..num_landmarks {
            self.itf8()?;
        }
        if major >= 3 {
            let crc_in = crc32(&[&self.raw]);
            let stored = self.i32le()? as u32;
            if self.check_crc && crc_in != stored {
                self.log().e(
                    "cram_read_container",
                    format_args!("Container header CRC32 failure"),
                );
                return None;
            }
        }
        let c = Container {
            length,
            ref_seq_id,
            ref_seq_start,
            num_records,
            num_bases,
            num_blocks,
            num_landmarks,
        };
        self.empty_container = c.is_empty_marker();
        Some(c)
    }

    fn block_head(&mut self) -> Option<BlockHead> {
        self.clear_raw();
        let method = self.byte()?;
        if method > 8 {
            self.log().e(
                "cram_read_block",
                format_args!("Unknown block compression method {method}"),
            );
            return None;
        }
        let ctype = self.byte()?;
        let cid = self.itf8()?;
        let csize = self.itf8()?;
        let usize_ = self.itf8()?;
        if method == 0 {
            if usize_ < 0 || csize != usize_ {
                return None;
            }
        } else if csize < 0 || usize_ < 0 {
            return None;
        }
        let mut hdr = [0u8; 17];
        hdr[0] = method;
        hdr[1] = ctype;
        let hl = 2 + self.raw.len();
        hdr[2..hl].copy_from_slice(&self.raw);
        Some(BlockHead {
            method,
            ctype,
            cid,
            csize,
            usize_,
            hdr,
            hl,
        })
    }

    /// `cram_read_block`, keeping the payload.
    pub fn block(&mut self, major: u8) -> Option<Block> {
        let head = self.block_head()?;
        let data = self.read_vec(head.body())?;
        let crc = if major >= 3 { self.i32le()? as u32 } else { 0 };
        Some(Block { head, data, crc })
    }

    /// `cram_read_block`, keeping only the first 9 payload bytes (all `cram_expand_method` looks at).
    pub fn block_peek(&mut self, major: u8) -> Option<(BlockHead, [u8; 9])> {
        let head = self.block_head()?;
        let n = head.body();
        let mut first = [0u8; 9];
        let k = n.min(9);
        if !self.read_exact(&mut first[..k]) || !self.skip((n - k) as u64) {
            return None;
        }
        if major >= 3 && !self.skip(4) {
            return None;
        }
        Some((head, first))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        let mut e = false;
        let mut cp = 0;
        assert_eq!(get32(&[0x7f], &mut cp, &mut e), 0x7f);
        cp = 0;
        assert_eq!(get32(&[0x81, 0x02], &mut cp, &mut e), 0x102);
        cp = 0;
        assert_eq!(get32(&[0xff, 0xff, 0xff, 0xff, 0x0f], &mut cp, &mut e), -1);
        assert!(!e);
        cp = 0;
        assert_eq!(get32(&[0xc0], &mut cp, &mut e), 0);
        assert!(e);
        e = false;
        cp = 0;
        assert_eq!(get64(&[0xc1, 0x02, 0x03], &mut cp, &mut e), 0x10203);
        let mut r = Reader::new(SliceSrc::new(&[0xe0, 0x01, 0x02, 0x03, 0xf0, 0, 0, 0, 0xf]));
        assert_eq!(r.itf8(), Some(0x10203));
        assert_eq!(r.itf8(), Some(0xf));
        assert_eq!(r.itf8(), None);
        assert_eq!(r.pos(), 9);
        let mut r = Reader::new(SliceSrc::new(&[0xff, 1, 2, 3, 4, 5, 6, 7, 8]));
        assert_eq!(r.ltf8(), Some(0x0102030405060708));
    }

    #[test]
    fn short_reads_consume_everything() {
        let mut r = Reader::new(SliceSrc::new(&[1, 2, 3]));
        let mut b = [0u8; 4];
        assert!(!r.read_exact(&mut b));
        assert_eq!(r.pos(), 3);
        let mut r = Reader::new(SliceSrc::new(&[1, 2, 3]));
        assert!(!r.skip(10));
        assert_eq!(r.pos(), 3);
    }
}
