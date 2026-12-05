//! Raw BAM records: read, filter and write records as the bytes htslib keeps in `bam1_t.data`,
//! without decoding them into noodles records. This is how `samtools view` gets its speed, and
//! the path samx uses wherever the options allow it.

pub mod cram;
pub mod sam;

use std::io::{self, Read};

use crate::index::bgzf::Reader as BgzfReader;
use crate::sort::record::from_bam_block;

pub use crate::sort::record::{RawRecord, endpos};

/// The record as htslib holds it in memory after `bam_read1`: the real CIGAR (bytes) and the aux
/// data. A CIGAR over 65535 ops stays in the record as a placeholder with `CG:B,I` moved to the
/// end of the aux data (see `from_bam_block`); htslib holds the real CIGAR and no `CG` tag.
pub fn mem_view(rec: &[u8]) -> (&[u8], &[u8]) {
    let aux = rec.aux();
    match crate::sort::record::cg_cigar(rec) {
        Some((cg_at, real)) => (real, &aux[..cg_at - 2]),
        None => (rec.cigar_bytes(), aux),
    }
}

/// `bam_read1` + `sam_read1_bam`: the next record (the bytes after `block_size`, fixed up as
/// htslib leaves them in memory) into `rec`. `Ok(false)` at a clean EOF.
pub fn next_record<R: Read>(
    r: &mut BgzfReader<R>,
    n_targets: i32,
    rec: &mut Vec<u8>,
) -> io::Result<bool> {
    // Fast path: the whole record lies in the current block; copy it out in one go.
    let rest = r.block_rest();
    if let Some(len) = rest.first_chunk::<4>().map(|b| i32::from_le_bytes(*b))
        && len >= 32
        && rest.len() - 4 >= len as usize
    {
        let total = 4 + len as usize;
        rec.clear();
        rec.extend_from_slice(&rest[4..total]);
        r.consume_block(total);
        from_bam_block(rec, n_targets)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.0))?;
        return Ok(true);
    }
    let mut b4 = [0u8; 4];
    let got = r.read(&mut b4)?;
    if got == 0 {
        return Ok(false);
    }
    if got != 4 {
        return Err(truncated());
    }
    let block_len = i32::from_le_bytes(b4);
    if block_len < 32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "[E::bam_read1] Corrupted BAM record",
        ));
    }
    let want = block_len as usize;
    // Reuse the buffer without zeroing it (bytes past `have` are overwritten before use), and
    // grow in steps so a corrupt length cannot force a huge allocation.
    rec.truncate(want);
    let mut have = 0;
    while have < want {
        let step = (want - have).min(1 << 20);
        if rec.len() < have + step {
            rec.resize(have + step, 0);
        }
        let got = r.read(&mut rec[have..have + step])?;
        have += got;
        if got < step {
            return Err(truncated());
        }
    }
    from_bam_block(rec, n_targets).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.0))?;
    Ok(true)
}

/// [`next_record`] decoded into a noodles record: htslib's `bam_read1` validation and fix-ups
/// (and its errors), then decoding. `raw` is scratch space kept between calls.
pub fn next_record_buf<R: Read>(
    r: &mut BgzfReader<R>,
    n_targets: i32,
    raw: &mut Vec<u8>,
    record: &mut noodles::sam::alignment::RecordBuf,
) -> io::Result<bool> {
    if !next_record(r, n_targets, raw)? {
        return Ok(false);
    }
    let mut src = &raw[..];
    noodles::bam::record::codec::decoder::decode(&mut src, record)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    Ok(true)
}

fn truncated() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "[E::bam_read1] Truncated BAM record",
    )
}

/// The reference names of `header`, by id (for [`sam::format_record`]).
pub fn ref_names(header: &crate::header::Header) -> Vec<&[u8]> {
    header
        .parsed()
        .reference_sequences()
        .keys()
        .map(|n| n.as_ref())
        .collect()
}
