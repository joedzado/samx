//! `-S`: samtools' split hash, reproduced exactly.
//!
//! samtools keys its `khash_t(c2stats)` with a pointer to the tag value inside the reused
//! `bam1_t` data buffer (`kh_put(…, split_name, …)` stores `split_name`, not its copy). Every
//! later record overwrites that buffer, so the stored keys read whatever the current record has
//! at the same offsets: lookups and rehashes then compare and hash the *current* bytes. Which
//! reads land in which split file depends on that, so it is emulated here: the buffer holds each
//! record's in-memory layout (name padded with NULs to a multiple of 4, CIGAR, sequence,
//! qualities, aux data) over the previous ones, and the hash is khash's (FNV-1a) open
//! addressing with quadratic probing, its 0.77 load factor and its rehash with kick-out.
//!
//! This is exact while the buffer does not grow (no record longer than all before it). When it
//! grows, htslib reallocates it and samtools' keys point into freed memory, whose contents
//! depend on the C library's allocator (KNOWN_DIFFERENCES.md): samx then assumes the buffer
//! grew in place, keeping its bytes.

use super::rec::Rec;

/// The emulated `bam1_t.data` buffer.
#[derive(Default)]
pub struct DataBuf {
    buf: Vec<u8>,
}

impl DataBuf {
    /// Copy `r` in as `bam_read1` leaves it; returns the offset of its `tag` value (at the type
    /// byte) when present.
    pub fn load(&mut self, r: &Rec<'_>, tag: [u8; 2]) -> Option<usize> {
        let l_qname = r.qname.len() + 1;
        let extranul = (4 - l_qname % 4) % 4;
        let cig = r.cigar_bytes();
        let l_data = l_qname + extranul + cig.len() + r.seq.len() + r.quals.len() + r.aux.len();
        if l_data > self.buf.len() {
            let m = (l_data as u32).checked_next_power_of_two().unwrap_or(0) as usize + 32;
            self.buf.resize(m.max(l_data), 0);
        }
        let b = &mut self.buf;
        let mut at = 0;
        for part in [
            r.qname,
            &[0u8][..],
            &[0u8; 3][..extranul],
            cig,
            r.seq,
            r.quals,
        ] {
            b[at..at + part.len()].copy_from_slice(part);
            at += part.len();
        }
        let aux_at = at;
        b[at..at + r.aux.len()].copy_from_slice(r.aux);
        let v = r.aux_get(tag)?;
        Some(aux_at + (v.as_ptr() as usize - r.aux.as_ptr() as usize))
    }

    /// The C string at `at` (to the first NUL or the end of the buffer).
    pub fn cstr(&self, at: usize) -> &[u8] {
        let s = self.buf.get(at..).unwrap_or(&[]);
        let n = s.iter().position(|&c| c == 0).unwrap_or(s.len());
        &s[..n]
    }
}

/// `kh_str_hash_func`: htslib 1.25's khash hashes C strings with FNV-1a.
fn str_hash(s: &[u8]) -> u32 {
    let mut h: u32 = 2166136261;
    for &c in s {
        h = (h ^ u32::from(c)).wrapping_mul(16777619);
    }
    h
}

const EMPTY: u8 = 2;
const DEL: u8 = 1;
const USED: u8 = 0;

/// `khash_t(c2stats)`: keys are buffer offsets, values stats indices.
#[derive(Default)]
pub struct SplitHash {
    flags: Vec<u8>,
    keys: Vec<usize>,
    vals: Vec<usize>,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
}

impl SplitHash {
    fn n_buckets(&self) -> u32 {
        self.flags.len() as u32
    }

    /// `kh_get`: the bucket holding `name`, if any.
    pub fn get(&self, buf: &DataBuf, name: &[u8]) -> Option<usize> {
        let nb = self.n_buckets();
        if nb == 0 {
            return None;
        }
        let mask = nb - 1;
        let mut i = str_hash(name) & mask;
        let last = i;
        let mut step = 0;
        while self.flags[i as usize] != EMPTY
            && (self.flags[i as usize] == DEL || buf.cstr(self.keys[i as usize]) != name)
        {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return None;
            }
        }
        (self.flags[i as usize] == USED).then_some(i as usize)
    }

    pub fn val(&self, bucket: usize) -> usize {
        self.vals[bucket]
    }

    /// `kh_put` with key `key` (an offset whose string is `name` now) and then
    /// `kh_val(…) = val` (overwriting the value when an equal key is found).
    pub fn put(&mut self, buf: &DataBuf, key: usize, val: usize) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets() > (self.size << 1) {
                self.resize(buf, self.n_buckets() - 1);
            } else {
                self.resize(buf, self.n_buckets() + 1);
            }
        }
        let name = buf.cstr(key).to_vec();
        let nb = self.n_buckets();
        let mask = nb - 1;
        let mut site = nb;
        let mut x = nb;
        let mut i = str_hash(&name) & mask;
        if self.flags[i as usize] == EMPTY {
            x = i;
        } else {
            let last = i;
            let mut step = 0;
            while self.flags[i as usize] != EMPTY
                && (self.flags[i as usize] == DEL || buf.cstr(self.keys[i as usize]) != name)
            {
                if self.flags[i as usize] == DEL {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == nb {
                x = if self.flags[i as usize] == EMPTY && site != nb {
                    site
                } else {
                    i
                };
            }
        }
        let xi = x as usize;
        match self.flags[xi] {
            EMPTY => {
                self.keys[xi] = key;
                self.flags[xi] = USED;
                self.size += 1;
                self.n_occupied += 1;
            }
            DEL => {
                self.keys[xi] = key;
                self.flags[xi] = USED;
                self.size += 1;
            }
            _ => {}
        }
        self.vals[xi] = val;
    }

    /// `kh_resize`
    fn resize(&mut self, buf: &DataBuf, want: u32) {
        let mut nnb = want.max(1).next_power_of_two();
        if nnb < 4 {
            nnb = 4;
        }
        let upper = (f64::from(nnb) * 0.77 + 0.5) as u32;
        if self.size >= upper {
            return;
        }
        let old_nb = self.n_buckets() as usize;
        let mut new_flags = vec![EMPTY; nnb as usize];
        if old_nb < nnb as usize {
            self.keys.resize(nnb as usize, 0);
            self.vals.resize(nnb as usize, 0);
        }
        let mask = nnb - 1;
        for j in 0..old_nb {
            if self.flags[j] != USED {
                continue;
            }
            let mut key = self.keys[j];
            let mut val = self.vals[j];
            self.flags[j] = DEL;
            loop {
                let mut i = str_hash(buf.cstr(key)) & mask;
                let mut step = 0;
                while new_flags[i as usize] != EMPTY {
                    step += 1;
                    i = (i + step) & mask;
                }
                new_flags[i as usize] = USED;
                let iu = i as usize;
                if iu < old_nb && self.flags[iu] == USED {
                    std::mem::swap(&mut key, &mut self.keys[iu]);
                    std::mem::swap(&mut val, &mut self.vals[iu]);
                    self.flags[iu] = DEL;
                } else {
                    self.keys[iu] = key;
                    self.vals[iu] = val;
                    break;
                }
            }
        }
        if old_nb > nnb as usize {
            self.keys.truncate(nnb as usize);
            self.vals.truncate(nnb as usize);
        }
        self.flags = new_flags;
        self.n_occupied = self.size;
        self.upper_bound = (f64::from(nnb) * 0.77 + 0.5) as u32;
    }

    /// The values in bucket order (`kh_begin` .. `kh_end`).
    pub fn values(&self) -> impl Iterator<Item = usize> + '_ {
        self.flags
            .iter()
            .zip(&self.vals)
            .filter(|(f, _)| **f == USED)
            .map(|(_, v)| *v)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash() {
        assert_eq!(str_hash(b""), 2166136261);
        assert_eq!(str_hash(b"a"), 0xe40c292c);
    }
}
