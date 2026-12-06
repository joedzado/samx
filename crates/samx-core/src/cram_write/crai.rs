//! `.crai` for an existing CRAM file: htslib's `cram_index_build`.
//!
//! The container and slice structure is read directly: one line per slice from its header, and
//! for multi-reference slices (reference id -2) one line per run of a reference, which needs the
//! slice's records (decoded minimally through a one-container copy of the file with a stand-in
//! SAM header). The lines are htslib's; the gzip stream around them is samx's own (htslib's zlib
//! output differs byte-wise, the decompressed text is the same).
//!
//! As in htslib, a container header that ends early or fails its CRC ends the index without an
//! error, and the file's end is checked for the EOF container only to warn when closing.

use std::io::{self, Read};

use super::CraiEntry;
use super::fmt::{EOF_V2, EOF_V3, put_itf8, put_ltf8};
use crate::index::deflate::crc32;

/// Why indexing stopped, with `sam_index_build3`'s return code. The lines are htslib's log, to
/// print before samtools' message.
#[derive(Debug)]
pub enum CraiError {
    /// -1: a read or format failure.
    Failed(Vec<String>),
    /// -2: the containers are not sorted.
    Unsorted(Vec<String>),
}

/// The lines so far (htslib leaves them in the index file) and the error.
pub type Partial = (Vec<CraiEntry>, CraiError);

/// A finished index and what htslib logs while building it and closing the file.
pub struct Built {
    pub entries: Vec<CraiEntry>,
    pub log: Vec<String>,
}

const EOF_ABSENT: &str = "[W::hts_close] EOF marker is absent. The input is probably truncated";

fn fail(m: impl Into<String>) -> CraiError {
    CraiError::Failed(vec![m.into()])
}

/// A reader that keeps count of the bytes read.
struct Counted<R> {
    inner: R,
    pos: u64,
}

impl<R: Read> Counted<R> {
    /// Fill `buf`; `Ok(false)` at a clean end of input before the first byte.
    fn exact(&mut self, buf: &mut [u8]) -> io::Result<bool> {
        let mut n = 0;
        while n < buf.len() {
            match self.inner.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        self.pos += n as u64;
        if n == 0 && !buf.is_empty() {
            return Ok(false);
        }
        if n < buf.len() {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        Ok(true)
    }

    fn byte(&mut self, raw: &mut Vec<u8>) -> io::Result<u8> {
        let mut b = [0u8; 1];
        if !self.exact(&mut b)? {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        raw.push(b[0]);
        Ok(b[0])
    }

    fn itf8(&mut self, raw: &mut Vec<u8>) -> io::Result<i32> {
        let b0 = self.byte(raw)?;
        let n = b0.leading_ones() as usize;
        let mut v: u32 = match n {
            0 => return Ok(i32::from(b0)),
            1 => u32::from(b0 & 0x3f),
            2 => u32::from(b0 & 0x1f),
            3 => u32::from(b0 & 0x0f),
            _ => u32::from(b0 & 0x0f),
        };
        if n >= 4 {
            for _ in 0..3 {
                v = (v << 8) | u32::from(self.byte(raw)?);
            }
            v = (v << 4) | u32::from(self.byte(raw)? & 0x0f);
            return Ok(v as i32);
        }
        for _ in 0..n {
            v = (v << 8) | u32::from(self.byte(raw)?);
        }
        Ok(v as i32)
    }

    fn ltf8(&mut self, raw: &mut Vec<u8>) -> io::Result<i64> {
        let b0 = self.byte(raw)?;
        let n = (b0.leading_ones() as usize).min(8);
        let mut v: u64 = if n >= 7 {
            0
        } else {
            u64::from(b0 & (0x7f >> n))
        };
        for _ in 0..n {
            v = (v << 8) | u64::from(self.byte(raw)?);
        }
        Ok(v as i64)
    }
}

/// A container header as read (`raw`: its bytes).
struct ContainerHead {
    length: i32,
    ref_id: i32,
    start: i32,
    n_records: i32,
    landmarks: Vec<i32>,
    raw: Vec<u8>,
}

/// How `cram_read_container` ended.
enum Head {
    Container(ContainerHead),
    /// No container: the length did not read (`fd->eof` set) or a later field did not.
    End {
        eof_seen: bool,
    },
    /// The CRC did not match (logged).
    BadCrc,
}

/// `cram_read_container`.
fn read_container_head<R: Read>(r: &mut Counted<R>, major: u8) -> io::Result<Head> {
    let mut len = [0u8; 4];
    match r.exact(&mut len) {
        Ok(true) => {}
        Ok(false) => return Ok(Head::End { eof_seen: true }),
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => {
            return Ok(Head::End { eof_seen: true });
        }
        Err(e) => return Err(e),
    }
    match read_container_rest(r, major, len) {
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => Ok(Head::End { eof_seen: false }),
        other => other,
    }
}

fn read_container_rest<R: Read>(r: &mut Counted<R>, major: u8, len: [u8; 4]) -> io::Result<Head> {
    let mut raw = len.to_vec();
    let length = i32::from_le_bytes(len);
    let ref_id = r.itf8(&mut raw)?;
    let start = r.itf8(&mut raw)?;
    let _span = r.itf8(&mut raw)?;
    let n_records = r.itf8(&mut raw)?;
    if major >= 3 {
        r.ltf8(&mut raw)?;
    } else {
        r.itf8(&mut raw)?;
    }
    r.ltf8(&mut raw)?;
    let _n_blocks = r.itf8(&mut raw)?;
    let n = r.itf8(&mut raw)?;
    if !(0..=1_000_000).contains(&n) {
        return Ok(Head::End { eof_seen: false });
    }
    let mut landmarks = Vec::with_capacity(n as usize);
    for _ in 0..n {
        landmarks.push(r.itf8(&mut raw)?);
    }
    if major >= 3 {
        let mut crc = [0u8; 4];
        if !r.exact(&mut crc)? {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        if crc32(&raw) != u32::from_le_bytes(crc) {
            return Ok(Head::BadCrc);
        }
        raw.extend_from_slice(&crc);
    }
    Ok(Head::Container(ContainerHead {
        length,
        ref_id,
        start,
        n_records,
        landmarks,
        raw,
    }))
}

/// Integer readers over a byte slice.
struct Cur<'a>(&'a [u8]);

impl Cur<'_> {
    fn byte(&mut self) -> Option<u8> {
        let (&b, rest) = self.0.split_first()?;
        self.0 = rest;
        Some(b)
    }

    fn itf8(&mut self) -> Option<i32> {
        let b0 = self.byte()?;
        let n = b0.leading_ones() as usize;
        if n == 0 {
            return Some(i32::from(b0));
        }
        if n >= 4 {
            let mut v = u32::from(b0 & 0x0f);
            for _ in 0..3 {
                v = (v << 8) | u32::from(self.byte()?);
            }
            v = (v << 4) | u32::from(self.byte()? & 0x0f);
            return Some(v as i32);
        }
        let mut v = u32::from(b0 & (0x7f >> n));
        for _ in 0..n {
            v = (v << 8) | u32::from(self.byte()?);
        }
        Some(v as i32)
    }

    fn ltf8(&mut self) -> Option<i64> {
        let b0 = self.byte()?;
        let n = (b0.leading_ones() as usize).min(8);
        let mut v: u64 = if n >= 7 {
            0
        } else {
            u64::from(b0 & (0x7f >> n))
        };
        for _ in 0..n {
            v = (v << 8) | u64::from(self.byte()?);
        }
        Some(v as i64)
    }
}

/// One block at the start of `src`: `(method, content type, data, total length)`.
fn block(src: &[u8], major: u8) -> Option<(u8, u8, &[u8], usize, usize)> {
    let mut c = Cur(src);
    let method = c.byte()?;
    let ctype = c.byte()?;
    let _id = c.itf8()?;
    let size = usize::try_from(c.itf8()?).ok()?;
    let raw_size = usize::try_from(c.itf8()?).ok()?;
    let head = src.len() - c.0.len();
    let data = c.0.get(..size)?;
    let total = head + size + if major >= 3 { 4 } else { 0 };
    (total <= src.len()).then_some((method, ctype, data, raw_size, total))
}

/// The bytes of a block's content (raw or gzip; htslib writes slice headers raw).
fn block_data(method: u8, data: &[u8], raw_size: usize) -> Option<Vec<u8>> {
    match method {
        0 => Some(data.to_vec()),
        1 => {
            let mut out = Vec::with_capacity(raw_size);
            flate2::read::MultiGzDecoder::new(data)
                .read_to_end(&mut out)
                .ok()?;
            Some(out)
        }
        _ => None,
    }
}

struct SliceHead {
    ref_id: i32,
    start: i64,
    span: i64,
    n_records: usize,
    /// The slice's bytes: its header block and its data blocks.
    size: usize,
}

const SLICE_HEADER: u8 = 2;

fn slice_head(src: &[u8], major: u8) -> Option<SliceHead> {
    let (method, ctype, data, raw_size, mut size) = block(src, major)?;
    if ctype != SLICE_HEADER {
        return None;
    }
    let data = block_data(method, data, raw_size)?;
    let mut c = Cur(&data);
    let ref_id = c.itf8()?;
    let (start, span) = if major >= 4 {
        (c.ltf8()?, c.ltf8()?)
    } else {
        (i64::from(c.itf8()?), i64::from(c.itf8()?))
    };
    let n_records = usize::try_from(c.itf8()?).ok()?;
    if major >= 3 {
        c.ltf8()?;
    } else {
        c.itf8()?;
    }
    let n_blocks = usize::try_from(c.itf8()?).ok()?;
    for _ in 0..n_blocks {
        let (_, _, _, _, len) = block(src.get(size..)?, major)?;
        size += len;
    }
    Some(SliceHead {
        ref_id,
        start,
        span,
        n_records,
        size,
    })
}

/// A SAM header container holding `text`, for a stand-in file of version `major`.
fn header_container(major: u8, text: &[u8]) -> Vec<u8> {
    let mut data = (text.len() as i32).to_le_bytes().to_vec();
    data.extend_from_slice(text);
    let mut block = vec![0u8, 0u8];
    put_itf8(&mut block, 0);
    put_itf8(&mut block, data.len() as i32);
    put_itf8(&mut block, data.len() as i32);
    block.extend_from_slice(&data);
    if major >= 3 {
        let c = crc32(&block);
        block.extend_from_slice(&c.to_le_bytes());
    }
    let mut out = (block.len() as i32).to_le_bytes().to_vec();
    for v in [0, 0, 0, 0] {
        put_itf8(&mut out, v);
    }
    if major >= 3 {
        put_ltf8(&mut out, 0);
    } else {
        put_itf8(&mut out, 0);
    }
    put_ltf8(&mut out, 0);
    put_itf8(&mut out, 1);
    put_itf8(&mut out, 0);
    if major >= 3 {
        let c = crc32(&out);
        out.extend_from_slice(&c.to_le_bytes());
    }
    out.extend_from_slice(&block);
    out
}

/// A header with as many references and read groups as `text`, for decoding positions only
/// (the file's own header may hold what noodles rejects and htslib accepts).
fn stand_in_header(text: &[u8]) -> Vec<u8> {
    let mut out = b"@HD\tVN:1.6\n".to_vec();
    let (mut sq, mut rg) = (0usize, 0usize);
    for line in text.split(|&c| c == b'\n') {
        if line.starts_with(b"@SQ\t") {
            out.extend_from_slice(format!("@SQ\tSN:r{sq}\tLN:2147483647\n").as_bytes());
            sq += 1;
        } else if line.starts_with(b"@RG\t") {
            out.extend_from_slice(format!("@RG\tID:g{rg}\n").as_bytes());
            rg += 1;
        }
    }
    out
}

/// The SAM header text of a header container's body.
fn header_text(body: &[u8], major: u8) -> Option<Vec<u8>> {
    let (method, _, data, raw_size, _) = block(body, major)?;
    let d = block_data(method, data, raw_size)?;
    let n = usize::try_from(i32::from_le_bytes(d.get(..4)?.try_into().ok()?)).ok()?;
    Some(d.get(4..4 + n.min(d.len() - 4))?.to_vec())
}

/// `(reference id, position, end)` of each record of a container, decoded minimally from a
/// stand-in file holding only that container.
fn container_records(
    prefix: &[u8],
    head: &ContainerHead,
    body: &[u8],
    major: u8,
) -> io::Result<Vec<(i32, i64, i64)>> {
    use noodles::sam::alignment::Record as _;
    let mut file = Vec::with_capacity(prefix.len() + head.raw.len() + body.len() + 38);
    file.extend_from_slice(prefix);
    file.extend_from_slice(&head.raw);
    file.extend_from_slice(body);
    file.extend_from_slice(if major >= 3 { &EOF_V3[..] } else { &EOF_V2[..] });
    let mut r = noodles::cram::io::Reader::new(&file[..]);
    r.set_minimal_decoding(true);
    let header = r.read_header()?;
    let mut out = Vec::with_capacity(head.n_records.max(0) as usize);
    r.for_each_record(&header, |rec| {
        let tid = rec
            .reference_sequence_id(&header)
            .transpose()?
            .map_or(-1, |t| t as i32);
        let apos = rec
            .alignment_start()
            .transpose()?
            .map_or(0, |p| usize::from(p) as i64);
        let unmapped = rec.flags()?.is_unmapped();
        let span = if unmapped {
            0
        } else {
            rec.cigar().alignment_span()? as i64
        };
        let aend = if span > 0 { apos + span - 1 } else { apos };
        out.push((tid, apos, aend));
        Ok(true)
    })?;
    Ok(out)
}

/// `cram_index_build` over a CRAM stream.
pub fn build<R: Read>(input: R) -> Result<Built, Partial> {
    let mut entries = Vec::new();
    let mut log = Vec::new();
    match build_into(input, &mut entries, &mut log) {
        Ok(()) => Ok(Built { entries, log }),
        Err(mut e) => {
            let (CraiError::Failed(l) | CraiError::Unsorted(l)) = &mut e;
            log.append(l);
            *l = log;
            Err((entries, e))
        }
    }
}

fn build_into<R: Read>(
    input: R,
    out: &mut Vec<CraiEntry>,
    log: &mut Vec<String>,
) -> Result<(), CraiError> {
    let read_fail = |e: io::Error| fail(format!("[E::cram_index_build] {e}"));
    let mut r = Counted {
        inner: input,
        pos: 0,
    };
    let mut def = [0u8; 26];
    if !r.exact(&mut def).map_err(read_fail)? || &def[..4] != b"CRAM" {
        return Err(fail("[E::cram_index_build] not a CRAM file"));
    }
    let major = def[4];
    if major == 1 {
        // CRAM 1: an `int32` header length and the text, then ITF8-length containers. htslib
        // 1.25 cannot write them; a header-only file indexes as empty, with `hts_close`'s
        // warning (it has no EOF container).
        let mut len = [0u8; 4];
        if !matches!(r.exact(&mut len), Ok(true)) {
            return Err(fail("[E::cram_index_build] missing SAM header"));
        }
        let mut text = vec![0u8; i32::from_le_bytes(len).max(0) as usize];
        if !text.is_empty() && !matches!(r.exact(&mut text), Ok(true)) {
            return Err(fail("[E::cram_index_build] missing SAM header"));
        }
        let mut b = [0u8; 1];
        return match r.exact(&mut b) {
            Ok(false) => {
                log.push(EOF_ABSENT.into());
                Ok(())
            }
            _ => Err(fail(format!(
                "[E::cram_index_build] CRAM version {major}.{} containers are not supported by samx",
                def[5]
            ))),
        };
    }
    if !(2..=3).contains(&major) {
        return Err(fail(format!(
            "[E::cram_index_build] CRAM version {major}.{} is not supported by samx",
            def[5]
        )));
    }
    // The SAM header container (`cram_dopen` reads it; indexing starts after it).
    let Head::Container(hc) = read_container_head(&mut r, major).map_err(read_fail)? else {
        return Err(fail("[E::cram_index_build] missing SAM header"));
    };
    let mut hbody = vec![0u8; hc.length.max(0) as usize];
    if !hbody.is_empty() && !matches!(r.exact(&mut hbody), Ok(true)) {
        return Err(fail("[E::cram_index_build] missing SAM header"));
    }
    let text = header_text(&hbody, major)
        .ok_or_else(|| fail("[E::cram_index_build] invalid SAM header"))?;
    // `sam_hrecs_update_hashes` when the header is parsed.
    let mut seen: std::collections::HashSet<&[u8]> = Default::default();
    for l in text.split(|&c| c == b'\n') {
        if let Some(id) = l
            .starts_with(b"@RG\t")
            .then(|| crate::header::line_tag(l, b"ID"))
            .flatten()
            && !seen.insert(id)
        {
            log.push(format!(
                "[W::sam_hrecs_update_hashes] Duplicate entry \"{}\" in sam header",
                String::from_utf8_lossy(id)
            ));
        }
    }
    let mut prefix = def.to_vec();
    prefix.extend_from_slice(&header_container(major, &stand_in_header(&text)));

    let (mut last_ref, mut last_start) = (-9i64, -9i64);
    // `fd->empty_container`: the last container read was the EOF container.
    let mut after_eof = false;
    loop {
        let cpos = r.pos;
        let c = match read_container_head(&mut r, major) {
            Ok(Head::Container(c)) => c,
            Ok(Head::End { eof_seen }) => {
                // v2.0 files have no EOF container.
                if eof_seen && !after_eof && !(major == 2 && def[5] == 0) {
                    log.push(EOF_ABSENT.into());
                }
                return Ok(());
            }
            Ok(Head::BadCrc) => {
                log.push("[E::cram_read_container] Container header CRC32 failure".into());
                return Ok(());
            }
            // htslib stops silently on read errors here too.
            Err(_) => return Ok(()),
        };
        after_eof = c.n_records == 0 && c.ref_id == -1 && c.start == 0x454f46;
        let offset = c.raw.len();
        let mut body = vec![0u8; c.length.max(0) as usize];
        if !body.is_empty() && !matches!(r.exact(&mut body), Ok(true)) {
            // A block or slice that does not read: -1, nothing logged.
            return Err(CraiError::Failed(Vec::new()));
        }
        // The compression header block.
        let Some((_, ctype, _, _, ch_len)) = block(&body, major) else {
            return Err(CraiError::Failed(Vec::new()));
        };
        if ctype != 1 {
            return Err(fail(format!(
                "[E::cram_index_build] Expected a compression header block at pos {}",
                cpos + offset as u64
            )));
        }
        if i64::from(c.ref_id) == last_ref && i64::from(c.start) < last_start {
            return Err(CraiError::Unsorted(vec![
                "[E::cram_index_build] CRAM file is not sorted by chromosome / position".into(),
            ]));
        }
        last_ref = i64::from(c.ref_id);
        last_start = i64::from(c.start);

        let mut at = ch_len;
        let mut records: Option<Vec<(i32, i64, i64)>> = None;
        let mut rec_at = 0usize;
        for (j, &landmark) in c.landmarks.iter().enumerate() {
            if at as i64 != i64::from(landmark) {
                return Err(fail(format!(
                    "[E::cram_index_container] CRAM slice offset {at} does not match landmark {j} in container header ({landmark})"
                )));
            }
            let s = body
                .get(at..)
                .and_then(|b| slice_head(b, major))
                .ok_or_else(|| fail("[E::cram_index_build] invalid slice"))?;
            if s.size > i32::MAX as usize {
                return Err(fail(format!(
                    "[E::cram_index_slice] CRAM slice is too big ({} bytes)",
                    s.size
                )));
            }
            if s.ref_id == -2 {
                if records.is_none() {
                    records = Some(
                        container_records(&prefix, &c, &body, major)
                            .map_err(|e| fail(format!("[E::cram_index_build] {e}")))?,
                    );
                }
                let all = records.as_deref().unwrap_or(&[]);
                let these = all.get(rec_at..rec_at + s.n_records).unwrap_or(&[]);
                multiref(these, cpos, landmark, s.size as i64, out)?;
            } else {
                out.push(CraiEntry {
                    ref_id: s.ref_id,
                    start: s.start,
                    span: s.span,
                    container: cpos,
                    landmark: i64::from(landmark),
                    size: s.size as i64,
                });
            }
            rec_at += s.n_records;
            at += s.size;
        }
        if at != body.len() {
            return Err(fail(format!(
                "[E::cram_index_build] Length {} in container header at offset {cpos} does not match block lengths ({at})",
                c.length
            )));
        }
    }
}

/// `cram_index_build_multiref`: a line per run of a reference.
fn multiref(
    recs: &[(i32, i64, i64)],
    cpos: u64,
    landmark: i32,
    size: i64,
    out: &mut Vec<CraiEntry>,
) -> Result<(), CraiError> {
    let (mut cur, mut start, mut end) = (-2i32, 0i64, i64::from(i32::MIN));
    let (mut last_ref, mut last_pos) = (-9i32, -9i64);
    let line = |r: i32, s: i64, e: i64| CraiEntry {
        ref_id: r,
        start: s,
        span: e - s + 1,
        container: cpos,
        landmark: i64::from(landmark),
        size,
    };
    for &(tid, apos, aend) in recs {
        if tid == last_ref && apos < last_pos {
            // -2, which `cram_index_container`'s caller turns into -1.
            return Err(CraiError::Failed(vec![
                "[E::cram_index_build_multiref] CRAM file is not sorted by chromosome / position"
                    .into(),
            ]));
        }
        last_ref = tid;
        last_pos = apos;
        if tid == cur {
            end = end.max(aend);
            continue;
        }
        if cur != -2 {
            out.push(line(cur, start, end));
        }
        cur = tid;
        start = apos;
        end = aend;
    }
    if cur != -2 {
        out.push(line(cur, start, end));
    }
    Ok(())
}
