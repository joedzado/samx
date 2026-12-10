//! Per-record checksums: the flag + sequence, name, quality, aux, position, mate and CIGAR CRCs
//! of `checksum()` and `hash_aux()` (`bam_checksum.c`), computed on raw BAM records without
//! allocating per record.

use samx_core::sort::record::{RawRecord, real_cigar};

use super::Opts;
use super::crc::crc32;
use super::sums::Crcs;
use crate::cmd::rawbam::{aux2i, skip_aux};

const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// Complement of each nibble code, as `"=TGKCYSBAWRDMHVN"`.
const COMP: &[u8; 16] = b"=TGKCYSBAWRDMHVN";

/// A pair of nibbles to a pair of ASCII bases (`code2fwdbase`).
const FWD: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [NT16[i >> 4], NT16[i & 15]];
        i += 1;
    }
    t
};

/// A pair of nibbles to a pair of complemented bases in reverse order (`code2revbase`).
const REV: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [COMP[i & 15], COMP[i >> 4]];
        i += 1;
    }
    t
};

/// `fill_seq_qual`: ASCII bases (reverse complemented for a reverse read when asked to) and
/// qualities plus 33 (wrapping, so a missing 0xff becomes a space). `seq` is the packed
/// sequence, `qual` the raw qualities, `n` the read length.
fn fill_seq_qual(
    rev_comp: bool,
    reverse: bool,
    seq: &[u8],
    qual: &[u8],
    sb: &mut Vec<u8>,
    qb: &mut Vec<u8>,
) {
    let n = qual.len();
    sb.clear();
    sb.resize(n, 0);
    qb.clear();
    if reverse && rev_comp {
        qb.extend(qual.iter().rev());
    } else {
        qb.extend_from_slice(qual);
    }
    // A separate pass so it vectorises.
    for q in qb.iter_mut() {
        *q = q.wrapping_add(33);
    }
    let pairs = n / 2;
    if reverse && rev_comp {
        // Pair m of the input fills the m-th pair from the end of the output.
        for (d, &b) in sb[n % 2..]
            .as_rchunks_mut::<2>()
            .1
            .iter_mut()
            .rev()
            .zip(&seq[..pairs])
        {
            d.copy_from_slice(&REV[b as usize]);
        }
        if n % 2 == 1 {
            sb[0] = COMP[(seq[pairs] >> 4) as usize];
        }
    } else {
        for (d, &b) in sb.as_chunks_mut::<2>().0.iter_mut().zip(&seq[..pairs]) {
            d.copy_from_slice(&FWD[b as usize]);
        }
        if n % 2 == 1 {
            sb[n - 1] = NT16[(seq[pairs] >> 4) as usize];
        }
    }
}

/// `canonical_tag`: integer tags rewritten to their smallest encoding (unsigned when not
/// negative). Returns the bytes to hash: `tag` itself, or `buf` filled in.
fn canonical_tag<'a>(tag: &'a [u8], buf: &'a mut [u8; 7]) -> &'a [u8] {
    match tag[2] {
        b'C' | b'c' | b'S' | b's' | b'I' | b'i' => {
            let val = aux2i(&tag[2..]);
            let code = if val >= 0 {
                if val <= 255 {
                    b'C'
                } else if val <= 65535 {
                    b'S'
                } else {
                    b'I'
                }
            } else if (-128..=127).contains(&val) {
                b'c'
            } else if (-32768..=32767).contains(&val) {
                b's'
            } else {
                b'i'
            };
            if code == tag[2] {
                return tag;
            }
            buf[0] = tag[0];
            buf[1] = tag[1];
            buf[2] = code;
            let len = match code {
                b'C' | b'c' => {
                    buf[3] = val as u8;
                    4
                }
                b'S' | b's' => {
                    buf[3..5].copy_from_slice(&(val as u16).to_le_bytes());
                    5
                }
                _ => {
                    buf[3..7].copy_from_slice(&(val as u32).to_le_bytes());
                    7
                }
            };
            &buf[..len]
        }
        _ => tag,
    }
}

/// `tag_keep` is indexed by two characters in `'0'..='z'`.
const KEEP_DIM: usize = 75;

/// The tag selection of `-t`.
pub struct TagSel {
    /// `tag_keep[a-'0'][b-'0']`: 1 + position in the list for a listed tag, else 0.
    keep: Vec<i16>,
    /// Number of listed tags (0 when the list failed to parse, as in samtools).
    ntags: usize,
    /// The whole string starts with `*`: every tag but the listed ones, in name order.
    star: bool,
}

impl TagSel {
    /// Build the lookup table from the parsed tag tokens. `Err` is "Illegal tag ID".
    pub fn new(tag_str: &[u8], tokens: &[[u8; 2]]) -> Result<Self, [u8; 2]> {
        let mut keep = vec![0i16; KEEP_DIM * KEEP_DIM];
        let legal = |c: u8| (b'0'..=b'z').contains(&c);
        for (i, t) in tokens.iter().enumerate() {
            if t[0] != b'*' && !(legal(t[0]) && legal(t[1])) {
                return Err(*t);
            }
            if t[0] != b'*' {
                keep[(t[0] - b'0') as usize * KEEP_DIM + (t[1] - b'0') as usize] = (i + 1) as i16;
            }
        }
        Ok(Self {
            keep,
            ntags: tokens.len(),
            star: tag_str.first() == Some(&b'*'),
        })
    }

    #[inline]
    fn get(&self, a: u8, b: u8) -> i16 {
        self.keep[(a - b'0') as usize * KEEP_DIM + (b - b'0') as usize]
    }
}

/// Reusable buffers and the tag selection.
pub struct RecordHasher {
    seq: Vec<u8>,
    qual: Vec<u8>,
    aux: Vec<u8>,
    cigar: Vec<u8>,
    sel: TagSel,
    /// (start, length) of the tag chosen for each listed position.
    chosen: Vec<(usize, usize)>,
    /// `-a` style: every tag but the listed, by (name, original index).
    ids: Vec<u32>,
    star_tags: Vec<(usize, usize)>,
}

/// What hashing a record found.
pub struct Hashed {
    pub crcs: Crcs,
    /// The read group (`RG:Z`), as the byte range of its value in the record.
    pub rg: Option<(usize, usize)>,
}

/// A record cannot be hashed (cannot happen for records `bam_read1` accepted; kept as an error
/// rather than a panic) or has 4000 or more tags that must be hashed (`hash_aux` gives up).
pub struct HashError;

impl RecordHasher {
    pub fn new(sel: TagSel) -> Self {
        Self {
            seq: Vec::new(),
            qual: Vec::new(),
            aux: Vec::new(),
            cigar: Vec::new(),
            chosen: vec![(0, 0); sel.ntags],
            sel,
            ids: Vec::new(),
            star_tags: Vec::new(),
        }
    }

    /// `hash_aux`: the aux CRC (chained from `crc_seq`) and the read group.
    fn hash_aux(
        &mut self,
        rec: &[u8],
        aux_start: usize,
        end: usize,
        crc_seq: u32,
    ) -> Result<(u32, Option<(usize, usize)>), HashError> {
        let data = &rec[..end];
        self.aux.clear();
        let mut rg = None;
        let mut buf = [0u8; 7];
        let mut t = aux_start;
        let star = self.sel.star;
        if star {
            self.ids.clear();
            self.star_tags.clear();
        } else {
            self.chosen.iter_mut().for_each(|c| c.1 = 0);
        }
        // bam_aux_first / bam_aux_next: a tag needs more than two bytes
        while end.saturating_sub(t) > 2 {
            let tp = t + 2;
            if data[t] == b'R' && data[t + 1] == b'G' && data[tp] == b'Z' {
                let v = &data[tp + 1..];
                let l = v.iter().position(|&b| b == 0).unwrap_or(v.len());
                rg = Some((tp + 1, l));
            }
            let skipped = skip_aux(data, tp);
            if skipped.is_none() {
                // `bam_aux_next` on a tag it cannot skip.
                let _ = std::io::Write::flush(&mut std::io::stdout());
                samx_core::hts_log::error(
                    "bam_aux_next",
                    format_args!(
                        "Corrupted aux data for read {} flag {}",
                        String::from_utf8_lossy(rec.qname()),
                        rec.flag()
                    ),
                );
            }
            let next = skipped.filter(|&n| end - n > 2);
            let tag_end = next.unwrap_or(end);
            let (a, b) = (data[t], data[t + 1]);
            // Names outside '0'..'z' are skipped with `-t '*'`. With named tags samtools 1.25
            // never moves past such a tag (its `continue` skips `aux = aux_next`) and loops
            // forever; samx stops with an error (KNOWN_DIFFERENCES #2).
            let legal = (b'0'..=b'z').contains(&a) && (b'0'..=b'z').contains(&b);
            if !legal && !star {
                let _ = std::io::Write::flush(&mut std::io::stdout());
                eprintln!(
                    "[checksum] Illegal tag name '{}' in record \"{}\"",
                    String::from_utf8_lossy(&[a, b]),
                    String::from_utf8_lossy(rec.qname())
                );
                return Err(HashError);
            }
            if legal {
                let k = self.sel.get(a, b);
                if star {
                    if k == 0 {
                        let n = self.star_tags.len();
                        self.ids
                            .push((u32::from(a) << 24) | (u32::from(b) << 16) | n as u32);
                        self.star_tags.push((t, tag_end - t));
                        if n + 1 >= 4000 {
                            return Err(HashError);
                        }
                    }
                } else if k > 0 {
                    self.chosen[(k - 1) as usize] = (t, tag_end - t);
                }
            }
            match next {
                Some(n) => t = n,
                None => break,
            }
        }
        if star {
            self.ids.sort_unstable();
            for &id in &self.ids {
                let (s, l) = self.star_tags[(id & 0xffff) as usize];
                self.aux
                    .extend_from_slice(canonical_tag(&data[s..s + l], &mut buf));
            }
        } else {
            for &(s, l) in &self.chosen {
                if l != 0 {
                    self.aux
                        .extend_from_slice(canonical_tag(&data[s..s + l], &mut buf));
                }
            }
        }
        Ok((crc32(crc_seq, &self.aux), rg))
    }

    /// The checksums of one record (`rec` is the written form of a BAM record, without
    /// `block_size`). `flag_mask` is `o.flag_mask`; the optional columns follow `o`.
    pub fn hash(&mut self, rec: &[u8], o: &Opts, ver_major: i32) -> Result<Hashed, HashError> {
        let flag = rec.flag();
        let l_seq = rec.l_seq();
        let name_len = rec.l_read_name();
        let n_cigar = rec.n_cigar();
        let cigar_at = 32 + name_len;
        let seq_at = cigar_at + 4 * n_cigar;
        let qual_at = seq_at + l_seq.div_ceil(2);
        let aux_at = qual_at + l_seq;
        if aux_at > rec.len() {
            return Err(HashError);
        }
        // A CIGAR over 65535 operations lives in a trailing CG tag in the written form, while
        // htslib holds it in the CIGAR field and no CG tag.
        let real = real_cigar(rec);
        let real_n = real.ops().len();
        let aux_end = if real_n != n_cigar {
            rec.len().saturating_sub(8 + 4 * real_n).max(aux_at)
        } else {
            rec.len()
        };

        let flags = (i32::from(flag) & o.flag_mask) as u8;
        fill_seq_qual(
            o.rev_comp,
            flag & 16 != 0,
            &rec[seq_at..qual_at],
            &rec[qual_at..aux_at],
            &mut self.seq,
            &mut self.qual,
        );

        // flag + seq
        let crc = crc32(0, &[flags]);
        let seq = crc32(crc, &self.seq);
        // name (with its terminating NUL) + flag + seq
        let crc = crc32(0, &rec[32..32 + name_len]);
        let crc = crc32(crc, &[flags]);
        let name = crc32(crc, &self.seq);
        // flag + seq + qual
        let qual = crc32(seq, &self.qual);
        // flag + seq + aux tags
        let (aux, rg) = self.hash_aux(rec, aux_at, aux_end, seq)?;

        let mut c = Crcs::ONES;
        c.seq = seq;
        c.name = name;
        c.qual = qual;
        c.aux = aux;
        if o.check_pos {
            let mut b = [0u8; 12];
            b[..4].copy_from_slice(&rec.tid().to_le_bytes());
            b[4..].copy_from_slice(&i64::from(rec.pos()).to_le_bytes());
            c.pos = crc32(seq, &b);
        }
        if o.check_mate {
            let mut b = [0u8; 20];
            b[..4].copy_from_slice(&rec.mtid().to_le_bytes());
            b[4..12].copy_from_slice(&i64::from(rec.mpos()).to_le_bytes());
            let isize = i32::from_le_bytes([rec[28], rec[29], rec[30], rec[31]]);
            b[12..].copy_from_slice(&i64::from(isize).to_le_bytes());
            // version 1 checksums leave the template length out (a mistake kept for compatibility)
            c.mate = crc32(seq, if ver_major >= 2 { &b[..] } else { &b[..12] });
        }
        if o.check_cigar {
            let mapq = u32::from(rec[9]);
            let m = crc32(seq, &mapq.to_le_bytes());
            c.cigar = if real_n != n_cigar {
                self.cigar.clear();
                for op in real.ops() {
                    self.cigar.extend_from_slice(&op.to_le_bytes());
                }
                crc32(m, &self.cigar)
            } else {
                crc32(m, &rec[cigar_at..seq_at])
            };
        }
        Ok(Hashed { crcs: c, rg })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fill(rev: bool, packed: &[u8], n: usize) -> (Vec<u8>, Vec<u8>) {
        let qual: Vec<u8> = (0..n as u8).collect();
        let (mut s, mut q) = (Vec::new(), Vec::new());
        fill_seq_qual(true, rev, packed, &qual, &mut s, &mut q);
        (s, q)
    }

    #[test]
    fn sequence_decoding() {
        // ACGT N => A=1 C=2 G=4 T=8 N=15
        let packed = [0x12, 0x48, 0xf0];
        let (s, q) = fill(false, &packed, 5);
        assert_eq!(s, b"ACGTN");
        assert_eq!(q, [33, 34, 35, 36, 37]);
        // reverse complement: NACGT -> reversed ACGTN complemented
        let (s, q) = fill(true, &packed, 5);
        assert_eq!(s, b"NACGT");
        assert_eq!(q, [37, 36, 35, 34, 33]);
        let (s, _) = fill(true, &[0x12, 0x48], 4);
        assert_eq!(s, b"ACGT");
        // a missing quality (0xff) wraps to a space
        let (mut s, mut q) = (Vec::new(), Vec::new());
        fill_seq_qual(true, false, &[0x12], &[0xff, 0], &mut s, &mut q);
        assert_eq!(q, [32, 33]);
    }

    #[test]
    fn canonical_integers() {
        let mut b = [0u8; 7];
        // NM:s:1 -> NM:C:1
        assert_eq!(canonical_tag(b"NMs\x01\x00", &mut b), b"NMC\x01");
        // already smallest
        assert_eq!(canonical_tag(b"NMC\x01", &mut b), b"NMC\x01");
        // XA:i:-1 -> c
        assert_eq!(canonical_tag(b"XAi\xff\xff\xff\xff", &mut b), b"XAc\xff");
        // 300 as C-type cannot happen; as I it becomes S
        assert_eq!(
            canonical_tag(b"XAI\x2c\x01\x00\x00", &mut b),
            b"XAS\x2c\x01"
        );
        // 70000 stays I
        let t = b"XAi\x70\x11\x01\x00";
        assert_eq!(canonical_tag(t, &mut b), b"XAI\x70\x11\x01\x00");
        // other types pass through
        assert_eq!(canonical_tag(b"XAZab\0", &mut b), b"XAZab\0");
    }
}
