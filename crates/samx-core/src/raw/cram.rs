//! CRAM records as raw BAM records: noodles-cram decodes each record, `encode_bam` (vendored
//! patch) writes its BAM bytes, and htslib's CRAM decode fix-ups are applied to the bytes. The
//! result is what [`crate::io::fill_cram_md`] gives on a converted `RecordBuf`, without building
//! one.

use std::io;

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
