//! Reading the start of a file the way htslib does after `hts_open`: the raw `hFILE`
//! ([`Src`]: `hread`, `hpeek`, `kgetline2`) and the BGZF layer on top of it ([`Bgzf`]:
//! `bgzf_read_block` for BGZF blocks, concatenated plain gzip members and uncompressed data,
//! `bgzf_read`, `bgzf_getline`, `bgzf_peek`), including which failures set `errcode` (that
//! makes `bgzf_close` fail).
//!
//! Used for headers only (`quickcheck`, and `head` on inputs the samx-core readers don't take),
//! so it inflates single-threaded with flate2.

use std::io::{self, Read};

use flate2::{Crc, Decompress, FlushDecompress, Status};

/// `BGZF_MAX_BLOCK_SIZE`
const MAX_BLOCK: usize = 0x10000;
/// `BGZF_BLOCK_SIZE`: how much plain gzip input htslib reads at a time.
const BLOCK_SIZE: usize = 0xff00;
const HEADER: usize = 18;

/// A raw byte stream with look-ahead (htslib `hFILE` reading).
pub struct Src<R> {
    inner: R,
    buf: Vec<u8>,
    pos: usize,
    /// Bytes consumed (`htell`; peeking does not move it).
    consumed: u64,
}

impl<R: Read> Src<R> {
    pub fn new(inner: R) -> Self {
        Self {
            inner,
            buf: Vec::new(),
            pos: 0,
            consumed: 0,
        }
    }

    /// `htell`
    fn tell(&self) -> u64 {
        self.consumed
    }

    /// Buffer until `n` bytes are available or the stream ends.
    fn fill(&mut self, n: usize) -> io::Result<()> {
        if self.pos > 0 && self.pos == self.buf.len() {
            self.buf.clear();
            self.pos = 0;
        }
        while self.buf.len() - self.pos < n {
            let have = self.buf.len();
            let want = (n - (have - self.pos)).max(1 << 16);
            self.buf.resize(have + want, 0);
            let got = loop {
                match self.inner.read(&mut self.buf[have..]) {
                    Ok(k) => break k,
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => {
                        self.buf.truncate(have);
                        return Err(e);
                    }
                }
            };
            self.buf.truncate(have + got);
            if got == 0 {
                break;
            }
        }
        Ok(())
    }

    /// `hpeek`: up to `n` bytes without consuming them.
    pub fn peek(&mut self, n: usize) -> io::Result<&[u8]> {
        self.fill(n)?;
        let end = self.buf.len().min(self.pos + n);
        Ok(&self.buf[self.pos..end])
    }

    /// `hread`: fill `out` unless the stream ends first; returns the count.
    pub fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        let mut done = 0;
        while done < out.len() {
            if self.pos == self.buf.len() {
                self.fill(1)?;
                if self.pos == self.buf.len() {
                    break;
                }
            }
            let n = (out.len() - done).min(self.buf.len() - self.pos);
            out[done..done + n].copy_from_slice(&self.buf[self.pos..self.pos + n]);
            self.pos += n;
            done += n;
        }
        self.consumed += done as u64;
        Ok(done)
    }

    /// `kgetline2` (`hts_getline` on uncompressed text): a line without its `\n` (and the `\r`
    /// before it); `None` at EOF. A `\r` is only dropped when the line ended with `\n`.
    #[cfg(test)]
    pub fn getline(&mut self) -> io::Result<Option<Vec<u8>>> {
        let mut line = Vec::new();
        Ok(self.getline_into(&mut line)?.then_some(line))
    }

    /// [`Src::getline`] into `line` (cleared first): `false` at EOF.
    pub fn getline_into(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        loop {
            if self.pos == self.buf.len() {
                self.fill(1)?;
                if self.pos == self.buf.len() {
                    return Ok(!line.is_empty());
                }
            }
            let rest = &self.buf[self.pos..];
            match memchr::memchr(b'\n', rest) {
                Some(p) => {
                    line.extend_from_slice(&rest[..p]);
                    self.pos += p + 1;
                    self.consumed += p as u64 + 1;
                    if line.last() == Some(&b'\r') {
                        line.pop();
                    }
                    return Ok(true);
                }
                None => {
                    line.extend_from_slice(rest);
                    self.consumed += rest.len() as u64;
                    self.pos = self.buf.len();
                }
            }
        }
    }

    /// What is left: the buffered bytes, then the rest of the stream.
    pub fn into_rest(self) -> io::Chain<io::Cursor<Vec<u8>>, R> {
        let mut b = self.buf;
        b.drain(..self.pos);
        io::Cursor::new(b).chain(self.inner)
    }
}

/// htslib `check_header`: `Some(true)` BGZF, `Some(false)` other gzip, `None` not gzip.
fn check_header(h: &[u8]) -> Option<bool> {
    if h[0] != 31 || h[1] != 139 || h[2] != 8 {
        return None;
    }
    Some(
        h[3] & 4 != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2,
    )
}

/// A BGZF reader with htslib's semantics (`bgzf_read_init` + `bgzf_read_block`).
pub struct Bgzf<R> {
    src: Src<R>,
    /// `is_compressed`: the stream started with a gzip magic number (else it is read as is).
    compressed: bool,
    /// Set once a plain gzip member is met (`is_gzip && gz_stream`).
    gz: Option<Decompress>,
    gz_in: Vec<u8>,
    gz_pos: usize,
    block: Vec<u8>,
    cblock: Vec<u8>,
    off: usize,
    len: usize,
    /// `errcode != 0`: a read failed; `bgzf_close` then fails too.
    pub err: bool,
    /// htslib's `errcode` bits (`BGZF_ERR_*`).
    errcode: i32,
}

const BGZF_ERR_ZLIB: i32 = 1;
const BGZF_ERR_HEADER: i32 = 2;
const BGZF_ERR_IO: i32 = 4;
const BGZF_ERR_CRC: i32 = 32;

/// `bgzf_zerr` of a failed `inflate` (zlib's message for a data error).
fn zerr(e: &flate2::DecompressError) -> String {
    if e.needs_dictionary().is_some() {
        return "data was compressed using a dictionary".to_string();
    }
    e.message()
        .unwrap_or("invalid or incomplete IO")
        .to_string()
}

impl<R: Read> Bgzf<R> {
    /// `bgzf_hopen(hfile, "r")`.
    pub fn new(mut src: Src<R>) -> io::Result<Self> {
        let magic = src.peek(HEADER)?;
        let compressed = magic.len() == HEADER && magic[0] == 0x1f && magic[1] == 0x8b;
        Ok(Self {
            src,
            compressed,
            gz: None,
            gz_in: Vec::new(),
            gz_pos: 0,
            block: vec![0; MAX_BLOCK],
            cblock: vec![0; MAX_BLOCK],
            off: 0,
            len: 0,
            err: false,
            errcode: 0,
        })
    }

    fn fail<T>(&mut self) -> Result<T, ()> {
        self.err = true;
        Err(())
    }

    /// A failure that sets `code` in `errcode`.
    fn fail_with<T>(&mut self, code: i32) -> Result<T, ()> {
        self.errcode |= code;
        self.fail()
    }

    /// `hread` into the compressed-block buffer.
    fn hread_c(&mut self, from: usize, to: usize) -> Result<usize, ()> {
        let Self { src, cblock, .. } = self;
        src.read(&mut cblock[from..to]).or(Err(()))
    }

    /// `inflate_gzip_block`: inflate plain gzip members until the block is full or the input
    /// ends after a complete member.
    fn inflate_gzip(&mut self) -> Result<usize, ()> {
        let mut produced = 0usize;
        let mut input_eof = false;
        while produced < MAX_BLOCK {
            if !input_eof && self.gz_pos == self.gz_in.len() {
                self.gz_in.resize(BLOCK_SIZE, 0);
                let Ok(n) = self.src.read(&mut self.gz_in[..]) else {
                    return Err(());
                };
                self.gz_in.truncate(n);
                self.gz_pos = 0;
                if n < BLOCK_SIZE {
                    input_eof = true;
                }
            }
            let z = self.gz.as_mut().expect("gzip stream set up");
            let (in0, out0) = (z.total_in(), z.total_out());
            let r = z.decompress(
                &self.gz_in[self.gz_pos..],
                &mut self.block[produced..],
                FlushDecompress::Sync,
            );
            self.gz_pos += (z.total_in() - in0) as usize;
            produced += (z.total_out() - out0) as usize;
            match r {
                Err(e) => {
                    samx_core::hts_log::error(
                        "inflate_gzip_block",
                        format_args!("Inflate operation failed: {}", zerr(&e)),
                    );
                    return self.fail_with(BGZF_ERR_ZLIB);
                }
                Ok(Status::StreamEnd) => {
                    let more = self.gz_pos < self.gz_in.len()
                        || self.src.peek(1).map(|p| p.len() == 1).unwrap_or(false);
                    if more {
                        self.gz = Some(Decompress::new_gzip(15));
                    } else {
                        break;
                    }
                }
                Ok(Status::BufError) if input_eof && produced < MAX_BLOCK => {
                    samx_core::hts_log::error("inflate_gzip_block", "Gzip file truncated");
                    return self.fail_with(BGZF_ERR_IO);
                }
                Ok(_) => {}
            }
        }
        Ok(produced)
    }

    /// `inflate_gzip_block` from `bgzf_read_block` at `block_address`.
    fn gzip_block(&mut self, block_address: u64) -> Result<(), ()> {
        match self.inflate_gzip() {
            Ok(n) => {
                self.len = n;
                Ok(())
            }
            Err(()) => {
                samx_core::hts_log::error(
                    "bgzf_read_block",
                    format_args!("Reading GZIP stream failed at offset {block_address}"),
                );
                self.fail_with(BGZF_ERR_ZLIB)
            }
        }
    }

    /// `bgzf_read_block`: load the next block (`len == 0` at EOF).
    fn read_block(&mut self) -> Result<(), ()> {
        if self.err {
            return Err(());
        }
        self.off = 0;
        let mut block_address = self.src.tell();
        if !self.compressed {
            let Self { src, block, .. } = self;
            match src.read(&mut block[..]) {
                Ok(n) => self.len = n,
                Err(e) => {
                    samx_core::hts_log::error(
                        "bgzf_read_block",
                        format_args!(
                            "Failed to read uncompressed data at offset {block_address}: {}",
                            samx_core::hts_log::errno_text(&e)
                        ),
                    );
                    return self.fail_with(BGZF_ERR_IO);
                }
            }
            return Ok(());
        }
        if self.gz.is_some() {
            return self.gzip_block(block_address);
        }
        loop {
            let count = self.hread_c(0, HEADER).or_else(|()| self.fail())?;
            if count == 0 {
                self.len = 0;
                return Ok(());
            }
            let kind = if count == HEADER {
                check_header(&self.cblock[..HEADER])
            } else {
                None
            };
            match kind {
                None => {
                    samx_core::hts_log::error(
                        "bgzf_read_block",
                        format_args!(
                            "{} BGZF header at offset {block_address}",
                            if count == HEADER {
                                "Invalid"
                            } else {
                                "Failed to read"
                            }
                        ),
                    );
                    return self.fail_with(BGZF_ERR_HEADER);
                }
                Some(false) => {
                    // A plain gzip member: switch to zlib for the rest of the stream.
                    let more = self.hread_c(HEADER, BLOCK_SIZE).or_else(|()| self.fail())?;
                    self.gz_in = self.cblock[..HEADER + more].to_vec();
                    self.gz_pos = 0;
                    self.gz = Some(Decompress::new_gzip(15));
                    return self.gzip_block(block_address);
                }
                Some(true) => {}
            }
            let block_length =
                usize::from(u16::from_le_bytes([self.cblock[16], self.cblock[17]])) + 1;
            if block_length < HEADER {
                samx_core::hts_log::error(
                    "bgzf_read_block",
                    format_args!("Invalid BGZF block length at offset {block_address}"),
                );
                return self.fail_with(BGZF_ERR_HEADER);
            }
            let got = self
                .hread_c(HEADER, block_length)
                .or_else(|()| self.fail())?;
            if got != block_length - HEADER {
                samx_core::hts_log::error(
                    "bgzf_read_block",
                    format_args!(
                        "Failed to read BGZF block data at offset {block_address} expected {} \
                         bytes; hread returned {got}",
                        block_length - HEADER
                    ),
                );
                return self.fail_with(BGZF_ERR_IO);
            }
            let crc_at = block_length - 8;
            let expected = u32::from_le_bytes([
                self.cblock[crc_at],
                self.cblock[crc_at + 1],
                self.cblock[crc_at + 2],
                self.cblock[crc_at + 3],
            ]);
            let mut z = Decompress::new(false);
            let r = z.decompress(
                &self.cblock[HEADER..block_length],
                &mut self.block[..],
                FlushDecompress::Finish,
            );
            if !matches!(r, Ok(Status::StreamEnd)) {
                // `bgzf_uncompress` with libdeflate: 3 when the output does not fit in a
                // block, else 1 (bad data).
                let code = if r.is_ok() && z.total_out() as usize == MAX_BLOCK {
                    3
                } else {
                    1
                };
                samx_core::hts_log::error(
                    "bgzf_uncompress",
                    format_args!("Inflate operation failed: {code}"),
                );
                return self.fail_with(BGZF_ERR_ZLIB);
            }
            let count = z.total_out() as usize;
            let mut crc = Crc::new();
            crc.update(&self.block[..count]);
            if crc.sum() != expected {
                samx_core::hts_log::error("bgzf_uncompress", "CRC32 checksum mismatch");
                return self.fail_with(BGZF_ERR_CRC | BGZF_ERR_ZLIB);
            }
            if count > 0 {
                self.len = count;
                return Ok(());
            }
            // An empty block: the next one starts here.
            block_address = self.src.tell();
        }
    }

    /// `bgzf_read`: `Ok` with a short count at EOF, `Err` on a read error.
    pub fn read(&mut self, out: &mut [u8]) -> Result<usize, ()> {
        let mut done = 0;
        while done < out.len() {
            if self.off >= self.len {
                if self.read_block().is_err() {
                    samx_core::hts_log::error(
                        "bgzf_read",
                        format_args!(
                            "Read block operation failed with error {} after {done} of {} bytes",
                            self.errcode,
                            out.len()
                        ),
                    );
                    self.errcode |= BGZF_ERR_ZLIB;
                    return Err(());
                }
                if self.len == 0 {
                    break;
                }
            }
            let n = (out.len() - done).min(self.len - self.off);
            out[done..done + n].copy_from_slice(&self.block[self.off..self.off + n]);
            self.off += n;
            done += n;
            if self.off == self.len {
                self.off = 0;
                self.len = 0;
            }
        }
        Ok(done)
    }

    /// `bgzf_getline(fp, '\n', str)`: `Ok(None)` at EOF, `Err` on a read error (also when part
    /// of a line was read). A trailing `\r` is dropped.
    #[cfg(test)]
    pub fn getline(&mut self) -> Result<Option<Vec<u8>>, ()> {
        let mut line = Vec::new();
        Ok(self.getline_into(&mut line)?.then_some(line))
    }

    /// [`Bgzf::getline`] into `line` (cleared first): `Ok(false)` at EOF.
    pub fn getline_into(&mut self, line: &mut Vec<u8>) -> Result<bool, ()> {
        line.clear();
        let mut state = 0;
        while state == 0 {
            if self.off >= self.len {
                if self.read_block().is_err() {
                    return Err(());
                }
                if self.len == 0 {
                    state = -1;
                    break;
                }
            }
            let rest = &self.block[self.off..self.len];
            let l = match memchr::memchr(b'\n', rest) {
                Some(p) => {
                    state = 1;
                    p
                }
                None => rest.len(),
            };
            line.extend_from_slice(&rest[..l]);
            self.off += l + 1;
            if self.off >= self.len {
                self.off = 0;
                self.len = 0;
            }
        }
        if line.is_empty() && state < 0 {
            return Ok(false);
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(true)
    }

    /// `bgzf_peek`: the next byte, `Ok(None)` at EOF.
    pub fn peek(&mut self) -> Result<Option<u8>, ()> {
        if self.off >= self.len {
            self.read_block()?;
        }
        Ok((self.off < self.len).then(|| self.block[self.off]))
    }
}

impl<R: Read> Read for Bgzf<R> {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if self.off >= self.len {
            self.read_block()
                .map_err(|()| io::Error::new(io::ErrorKind::InvalidData, "BGZF read error"))?;
            if self.len == 0 {
                return Ok(0);
            }
        }
        let n = out.len().min(self.len - self.off);
        out[..n].copy_from_slice(&self.block[self.off..self.off + n]);
        self.off += n;
        if self.off == self.len {
            self.off = 0;
            self.len = 0;
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn gz(data: &[u8]) -> Vec<u8> {
        let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    #[test]
    fn plain_gzip_members_and_truncation() {
        let mut two = gz(b"@HD\tVN:1.6\nline2\n");
        two.extend(gz(b"third\n"));
        let mut b = Bgzf::new(Src::new(&two[..])).unwrap();
        assert_eq!(b.getline().unwrap().unwrap(), b"@HD\tVN:1.6");
        assert_eq!(b.peek().unwrap(), Some(b'l'));
        assert_eq!(b.getline().unwrap().unwrap(), b"line2");
        assert_eq!(b.getline().unwrap().unwrap(), b"third");
        assert_eq!(b.getline().unwrap(), None);
        assert!(!b.err);

        let whole = gz(b"@HD\tVN:1.6\nmore text\n");
        let cut = &whole[..whole.len() - 6];
        let mut b = Bgzf::new(Src::new(cut)).unwrap();
        assert!(b.getline().is_err());
        assert!(b.err);
    }

    #[test]
    fn uncompressed_and_crlf() {
        let mut b = Bgzf::new(Src::new(&b"a\r\nb"[..])).unwrap();
        assert_eq!(b.getline().unwrap().unwrap(), b"a");
        assert_eq!(b.getline().unwrap().unwrap(), b"b");
        let mut s = Src::new(&b"x\r\ny\r"[..]);
        assert_eq!(s.getline().unwrap().unwrap(), b"x");
        assert_eq!(s.getline().unwrap().unwrap(), b"y\r");
        assert_eq!(s.getline().unwrap(), None);
    }
}
