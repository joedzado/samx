//! The BAM side of `cat` (`bam_cat` in `bam_cat.c`): find where a BAM's header ends, and copy
//! the rest of the BGZF stream raw.
//!
//! samtools reads each input's header with `bam_hdr_read`, which leaves the BGZF reader inside
//! the block that holds the end of the header. The bytes of that block after the header are
//! recompressed into the output (`bgzf_write` + `bgzf_flush`); everything after the block is
//! copied as raw bytes, except the last 28 bytes (the EOF marker) which are dropped when they
//! look like one.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::sync::{Arc, Mutex};

use samx_core::sort::BgzfWriter;

/// The BGZF EOF marker is an empty block of this size (`BGZF_EMPTY_BLOCK_SIZE`).
pub const EOF_SIZE: usize = 28;
/// `BGZF_MAX_BLOCK_SIZE`
const MAX_BLOCK: usize = 0x10000;
/// Size of the raw copy buffer (samtools uses 64 KiB).
pub const EOF_BLOCK: [u8; EOF_SIZE] = *b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00";
pub const COPY_BUF: usize = 1 << 20;

#[derive(Debug)]
pub enum ScanError {
    /// The input is not (the start of) a BGZF stream with a BAM header.
    NotBam,
    /// The stream ends or is damaged before the header is complete.
    Truncated,
    Io(io::Error),
}

impl std::fmt::Display for ScanError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ScanError::NotBam => f.write_str("not a BAM file"),
            ScanError::Truncated => f.write_str("truncated or damaged BAM header"),
            ScanError::Io(e) => e.fmt(f),
        }
    }
}

/// Where a BAM input's header ends.
pub struct Scanned {
    /// The BGZF blocks read for the header, exactly as in the file.
    pub raw: Vec<u8>,
    /// The decompressed header (`BAM\1`, text, references).
    pub header: Vec<u8>,
    /// Decompressed bytes of the last block after the header.
    pub leftover: Vec<u8>,
}

fn read_exact_or_eof<R: Read + ?Sized>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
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

/// Read and inflate one BGZF block. `Ok(None)` at a clean end of input. The raw bytes of the
/// block are appended to `raw`.
fn read_block<R: Read>(
    r: &mut R,
    raw: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> Result<Option<()>, ScanError> {
    let mut head = [0u8; 12];
    let n = read_exact_or_eof(r, &mut head).map_err(ScanError::Io)?;
    if n == 0 {
        return Ok(None);
    }
    if n < 12 {
        return Err(if n >= 2 && head[..2] != [0x1f, 0x8b] {
            ScanError::NotBam
        } else {
            ScanError::Truncated
        });
    }
    // gzip with an extra field holding the BGZF `BC` subfield.
    if head[0] != 0x1f || head[1] != 0x8b || head[2] != 8 || head[3] & 4 == 0 {
        return Err(ScanError::NotBam);
    }
    let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
    let mut extra = vec![0u8; xlen];
    if read_exact_or_eof(r, &mut extra).map_err(ScanError::Io)? < xlen {
        return Err(ScanError::Truncated);
    }
    let mut bsize = None;
    let mut p = 0;
    while p + 4 <= extra.len() {
        let slen = u16::from_le_bytes([extra[p + 2], extra[p + 3]]) as usize;
        if extra[p] == b'B' && extra[p + 1] == b'C' && slen == 2 && p + 6 <= extra.len() {
            bsize = Some(u16::from_le_bytes([extra[p + 4], extra[p + 5]]) as usize + 1);
        }
        p += 4 + slen;
    }
    let total = bsize.ok_or(ScanError::NotBam)?;
    let rest = total
        .checked_sub(12 + xlen + 8)
        .ok_or(ScanError::Truncated)?;
    let mut body = vec![0u8; rest + 8];
    if read_exact_or_eof(r, &mut body).map_err(ScanError::Io)? < body.len() {
        return Err(ScanError::Truncated);
    }
    let crc = u32::from_le_bytes(body[rest..rest + 4].try_into().expect("4 bytes"));
    let isize = u32::from_le_bytes(body[rest + 4..].try_into().expect("4 bytes")) as usize;
    if isize > MAX_BLOCK {
        return Err(ScanError::Truncated);
    }
    let start = out.len();
    out.resize(start + isize, 0);
    let mut d = flate2::Decompress::new(false);
    let ok = d
        .decompress(
            &body[..rest],
            &mut out[start..],
            flate2::FlushDecompress::Finish,
        )
        .is_ok_and(|s| s == flate2::Status::StreamEnd)
        && d.total_out() as usize == isize;
    let mut c = flate2::Crc::new();
    c.update(&out[start..]);
    if !ok || c.sum() != crc {
        return Err(ScanError::Truncated);
    }
    raw.extend_from_slice(&head);
    raw.extend_from_slice(&extra);
    raw.extend_from_slice(&body);
    Ok(Some(()))
}

/// Resumable parse of the BAM header structure over decompressed bytes.
#[derive(Default)]
struct Walk {
    pos: usize,
    stage: u8,
    refs_left: u32,
}

impl Walk {
    /// `Ok(Some(end))` once the whole header is in `data`.
    fn step(&mut self, data: &[u8]) -> Result<Option<usize>, ScanError> {
        loop {
            match self.stage {
                0 => {
                    if data.len() < 8 {
                        if !b"BAM\x01".starts_with(&data[..data.len().min(4)]) {
                            return Err(ScanError::NotBam);
                        }
                        return Ok(None);
                    }
                    if &data[..4] != b"BAM\x01" {
                        return Err(ScanError::NotBam);
                    }
                    let l_text = u32::from_le_bytes(data[4..8].try_into().expect("4 bytes"));
                    self.pos = 8 + l_text as usize;
                    self.stage = 1;
                }
                1 => {
                    if data.len() < self.pos + 4 {
                        return Ok(None);
                    }
                    self.refs_left = u32::from_le_bytes(
                        data[self.pos..self.pos + 4].try_into().expect("4 bytes"),
                    );
                    self.pos += 4;
                    self.stage = 2;
                }
                _ => {
                    while self.refs_left > 0 {
                        if data.len() < self.pos + 4 {
                            return Ok(None);
                        }
                        let l_name = u32::from_le_bytes(
                            data[self.pos..self.pos + 4].try_into().expect("4 bytes"),
                        ) as usize;
                        let end = self.pos + 4 + l_name + 4;
                        if data.len() < end {
                            return Ok(None);
                        }
                        self.pos = end;
                        self.refs_left -= 1;
                    }
                    return Ok(Some(self.pos));
                }
            }
        }
    }
}

/// Read blocks from `r` until the BAM header is complete.
pub fn scan_header<R: Read>(r: &mut R) -> Result<Scanned, ScanError> {
    let mut raw = Vec::new();
    let mut data = Vec::new();
    let mut walk = Walk::default();
    loop {
        if read_block(r, &mut raw, &mut data)?.is_none() {
            return Err(if raw.is_empty() {
                ScanError::NotBam
            } else {
                ScanError::Truncated
            });
        }
        if data.is_empty() {
            continue; // an empty block before any data
        }
        if let Some(end) = walk.step(&data)? {
            let leftover = data[end..].to_vec();
            data.truncate(end);
            return Ok(Scanned {
                raw,
                header: data,
                leftover,
            });
        }
    }
}

struct Shared(Arc<Mutex<Vec<u8>>>);

impl Write for Shared {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.lock().expect("sink lock").extend_from_slice(b);
        Ok(b.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// `bgzf_write(data)` + `bgzf_flush` on a fresh writer at the default level: the BGZF blocks
/// samtools writes for `data` (full `0xff00` blocks, then one for the rest).
pub fn compress_segment(data: &[u8]) -> io::Result<Vec<u8>> {
    let buf = Arc::new(Mutex::new(Vec::with_capacity(data.len() / 2 + 64)));
    let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), -1, 1);
    w.write(data)?;
    w.finish()?;
    let mut out = std::mem::take(&mut *buf.lock().expect("sink lock"));
    out.truncate(out.len() - EOF_SIZE); // `finish` appends the EOF marker
    Ok(out)
}

#[derive(Debug)]
pub enum CopyError {
    /// The stream after the header holds fewer bytes than an EOF marker.
    Truncated,
    Read(io::Error),
    Write(io::Error),
}

/// `bgzf_raw_read` loop of `bam_cat`: copy everything from `r` to `w` except the last
/// [`EOF_SIZE`] bytes, which are kept in `ebuf` (and checked by [`check_tail`]).
pub fn copy_raw<R: Read + ?Sized, W: Write + ?Sized>(
    r: &mut R,
    w: &mut W,
    buf: &mut Vec<u8>,
    ebuf: &mut [u8; EOF_SIZE],
) -> Result<(), CopyError> {
    if buf.len() < COPY_BUF + EOF_SIZE {
        buf.resize(COPY_BUF + EOF_SIZE, 0);
    }
    let mut held = 0usize;
    let mut seen = 0u64;
    loop {
        let n = read_exact_or_eof(r, &mut buf[held..held + COPY_BUF]).map_err(CopyError::Read)?;
        if n == 0 {
            break;
        }
        seen += n as u64;
        let total = held + n;
        if total >= EOF_SIZE {
            w.write_all(&buf[..total - EOF_SIZE])
                .map_err(CopyError::Write)?;
            buf.copy_within(total - EOF_SIZE..total, 0);
            held = EOF_SIZE;
        } else {
            held = total;
        }
    }
    if seen > 0 && seen < EOF_SIZE as u64 {
        return Err(CopyError::Truncated);
    }
    if seen > 0 {
        ebuf.copy_from_slice(&buf[..EOF_SIZE]);
    }
    Ok(())
}

/// Copy the rest of `input` from `offset` like [`copy_raw`]. A regular file goes to `out` with
/// `sendfile` where available (no copy through user space): everything but the last
/// [`EOF_SIZE`] bytes, which are read separately into `ebuf`.
pub fn copy_file(
    out: &mut File,
    input: &mut File,
    offset: u64,
    buf: &mut Vec<u8>,
    ebuf: &mut [u8; EOF_SIZE],
) -> Result<(), CopyError> {
    #[cfg(target_os = "linux")]
    if let Ok(meta) = input.metadata()
        && meta.is_file()
    {
        use std::os::unix::fs::FileExt;
        let total = meta.len();
        let remaining = total.saturating_sub(offset);
        if remaining == 0 {
            return Ok(());
        }
        if remaining < EOF_SIZE as u64 {
            return Err(CopyError::Truncated);
        }
        match fast::send(out, input, offset, remaining - EOF_SIZE as u64) {
            Ok(true) => {
                return input
                    .read_exact_at(ebuf, total - EOF_SIZE as u64)
                    .map_err(CopyError::Read);
            }
            Ok(false) => {}
            Err(e) => return Err(CopyError::Write(e)),
        }
    }
    input
        .seek(SeekFrom::Start(offset))
        .map_err(CopyError::Read)?;
    copy_raw(input, out, buf, ebuf)
}

#[cfg(target_os = "linux")]
mod fast {
    use std::fs::File;
    use std::io;
    use std::os::fd::AsRawFd;

    unsafe extern "C" {
        // musl always uses 64-bit `off_t` and exports `sendfile` rather than `sendfile64`.
        #[cfg_attr(target_env = "musl", link_name = "sendfile")]
        fn sendfile64(out_fd: i32, in_fd: i32, offset: *mut i64, count: usize) -> isize;
    }

    /// `len` bytes of `input` from `offset` to `out`. `Ok(false)`: `sendfile` cannot do this
    /// pair of files (nothing was copied).
    pub fn send(out: &File, input: &File, offset: u64, mut len: u64) -> io::Result<bool> {
        const EINVAL: i32 = 22;
        const ENOSYS: i32 = 38;
        const ESPIPE: i32 = 29;
        const EXDEV: i32 = 18;
        const EOPNOTSUPP: i32 = 95;
        let mut off = offset as i64;
        let mut started = false;
        while len > 0 {
            let want = len.min(0x7fff_f000) as usize;
            // SAFETY: both descriptors are open for the duration of the call, and `off` is a
            // live `off_t` that the kernel updates.
            let n = unsafe { sendfile64(out.as_raw_fd(), input.as_raw_fd(), &mut off, want) };
            if n < 0 {
                let e = io::Error::last_os_error();
                if e.kind() == io::ErrorKind::Interrupted {
                    continue;
                }
                if !started
                    && matches!(
                        e.raw_os_error(),
                        Some(EINVAL | ENOSYS | ESPIPE | EXDEV | EOPNOTSUPP)
                    )
                {
                    return Ok(false);
                }
                return Err(e);
            }
            if n == 0 {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            started = true;
            len -= n as u64;
        }
        Ok(true)
    }
}

/// The check after a file's raw copy: `true` when the held-back 28 bytes look like an EOF
/// marker (gzip magic and ISIZE 0) and are therefore dropped.
pub fn tail_is_eof(ebuf: &[u8; EOF_SIZE]) -> bool {
    ebuf[0] == 31
        && ebuf[1] == 139
        && u32::from_le_bytes(ebuf[EOF_SIZE - 4..].try_into().expect("4 bytes")) == 0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bgzf(data: &[u8]) -> Vec<u8> {
        let mut v = compress_segment(data).unwrap();
        v.extend_from_slice(&[
            0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0,
            0, 0, 0, 0, 0,
        ]);
        v
    }

    fn header_bytes() -> Vec<u8> {
        let mut h = b"BAM\x01".to_vec();
        h.extend_from_slice(&5u32.to_le_bytes());
        h.extend_from_slice(b"@HD\n\0");
        h.extend_from_slice(&1u32.to_le_bytes());
        h.extend_from_slice(&2u32.to_le_bytes());
        h.extend_from_slice(b"x\0");
        h.extend_from_slice(&7u32.to_le_bytes());
        h
    }

    #[test]
    fn scans_header_and_leftover() {
        let mut data = header_bytes();
        let hl = data.len();
        data.extend_from_slice(b"records");
        let file = bgzf(&data);
        let s = scan_header(&mut &file[..]).unwrap();
        assert_eq!(s.header.len(), hl);
        assert_eq!(s.leftover, b"records");
        assert_eq!(s.raw.len(), file.len() - EOF_SIZE);
    }

    #[test]
    fn rejects_other_input() {
        assert!(matches!(
            scan_header(&mut &b"@HD\tVN:1.6\n"[..]),
            Err(ScanError::NotBam)
        ));
        let mut h = header_bytes();
        h[0] = b'X';
        assert!(matches!(
            scan_header(&mut &bgzf(&h)[..]),
            Err(ScanError::NotBam)
        ));
        assert!(matches!(
            scan_header(&mut &bgzf(b"BAM\x01")[..4]),
            Err(ScanError::Truncated)
        ));
    }

    #[test]
    fn raw_copy_holds_back_the_tail() {
        let data: Vec<u8> = (0..100u8).collect();
        let mut out = Vec::new();
        let mut buf = Vec::new();
        let mut e = [0u8; EOF_SIZE];
        copy_raw(&mut &data[..], &mut out, &mut buf, &mut e).unwrap();
        assert_eq!(out, &data[..72]);
        assert_eq!(&e[..], &data[72..]);
        let short = [1u8; 10];
        assert!(matches!(
            copy_raw(&mut &short[..], &mut out, &mut buf, &mut e),
            Err(CopyError::Truncated)
        ));
    }
}
