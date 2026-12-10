//! htslib's `khash` map with 64-bit keys (`KHASH_MAP_INIT_INT64`), ported exactly.
//!
//! samtools `phase` walks its fragment table in bucket order when it counts haplotypes, phases
//! fragments and lists them (the `EV` lines are sorted by an unstable sort afterwards), so the
//! output depends on where each key sits: same hash, quadratic probing, 0.77 load factor,
//! power-of-two growth, the in-place "kick-out" rehash and deleted-bucket reuse.

const HASH_UPPER: f64 = 0.77;

#[inline]
fn hash(key: u64) -> u32 {
    ((key >> 33) ^ key ^ (key << 11)) as u32
}

#[inline]
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

#[inline]
fn flag(flags: &[u32], i: u32) -> u32 {
    (flags[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3
}

#[inline]
fn is_empty(flags: &[u32], i: u32) -> bool {
    flag(flags, i) & 2 != 0
}

#[inline]
fn is_del(flags: &[u32], i: u32) -> bool {
    flag(flags, i) & 1 != 0
}

#[inline]
fn is_either(flags: &[u32], i: u32) -> bool {
    flag(flags, i) != 0
}

#[inline]
fn set_del_true(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] |= 1 << ((i & 0xf) << 1);
}

#[inline]
fn set_empty_false(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] &= !(2 << ((i & 0xf) << 1));
}

#[inline]
fn set_both_false(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] &= !(3 << ((i & 0xf) << 1));
}

fn kroundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// What `kh_put` found (`*ret`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Put {
    /// 0: the key was present.
    Present,
    /// 1: put in an empty bucket.
    Empty,
    /// 2: put in a deleted bucket.
    Deleted,
}

pub struct KhMap<V> {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<u64>,
    vals: Vec<V>,
}

impl<V: Copy + Default> Default for KhMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V: Copy + Default> KhMap<V> {
    pub fn new() -> Self {
        KhMap {
            n_buckets: 0,
            size: 0,
            n_occupied: 0,
            upper_bound: 0,
            flags: Vec::new(),
            keys: Vec::new(),
            vals: Vec::new(),
        }
    }

    /// `kh_end`
    #[inline]
    pub fn end(&self) -> u32 {
        self.n_buckets
    }

    /// `kh_size`
    #[inline]
    pub fn size(&self) -> u32 {
        self.size
    }

    /// `kh_exist`
    #[inline]
    pub fn exists(&self, i: u32) -> bool {
        !is_either(&self.flags, i)
    }

    #[inline]
    pub fn val(&self, i: u32) -> &V {
        &self.vals[i as usize]
    }

    #[inline]
    pub fn val_mut(&mut self, i: u32) -> &mut V {
        &mut self.vals[i as usize]
    }

    /// The buckets holding a key, in bucket order.
    #[cfg(test)]
    pub fn live(&self) -> impl Iterator<Item = u32> + '_ {
        (0..self.n_buckets).filter(|&i| self.exists(i))
    }

    fn resize(&mut self, new_n_buckets: u32) {
        let mut new_n = kroundup32(new_n_buckets);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * HASH_UPPER + 0.5) as u32 {
            return;
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize(new_n as usize, V::default());
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if is_either(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let mut val = self.vals[j as usize];
            set_del_true(&mut self.flags, j);
            loop {
                let mut i = hash(key) & new_mask;
                let mut step = 0u32;
                while !is_empty(&new_flags, i) {
                    step += 1;
                    i = (i + step) & new_mask;
                }
                set_empty_false(&mut new_flags, i);
                if i < self.n_buckets && !is_either(&self.flags, i) {
                    std::mem::swap(&mut self.keys[i as usize], &mut key);
                    std::mem::swap(&mut self.vals[i as usize], &mut val);
                    set_del_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    self.vals[i as usize] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (self.n_buckets as f64 * HASH_UPPER + 0.5) as u32;
    }

    /// `kh_put`: the bucket for `key` and how it was found.
    pub fn put(&mut self, key: u64) -> (u32, Put) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > self.size << 1 {
                self.resize(self.n_buckets - 1);
            } else {
                self.resize(self.n_buckets + 1);
            }
        }
        let mask = self.n_buckets - 1;
        let mut site = self.n_buckets;
        let mut x = site;
        let mut i = hash(key) & mask;
        if is_empty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
            let mut step = 0u32;
            while !is_empty(&self.flags, i)
                && (is_del(&self.flags, i) || self.keys[i as usize] != key)
            {
                if is_del(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = (i + step) & mask;
                if i == last {
                    x = site;
                    break;
                }
            }
            if x == self.n_buckets {
                x = if is_empty(&self.flags, i) && site != self.n_buckets {
                    site
                } else {
                    i
                };
            }
        }
        if is_empty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_both_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            (x, Put::Empty)
        } else if is_del(&self.flags, x) {
            self.keys[x as usize] = key;
            set_both_false(&mut self.flags, x);
            self.size += 1;
            (x, Put::Deleted)
        } else {
            (x, Put::Present)
        }
    }

    /// `kh_get`: the bucket holding `key`, or [`Self::end`].
    pub fn get(&self, key: u64) -> u32 {
        if self.n_buckets == 0 {
            return 0;
        }
        let mask = self.n_buckets - 1;
        let mut i = hash(key) & mask;
        let last = i;
        let mut step = 0u32;
        while !is_empty(&self.flags, i) && (is_del(&self.flags, i) || self.keys[i as usize] != key)
        {
            step += 1;
            i = (i + step) & mask;
            if i == last {
                return self.n_buckets;
            }
        }
        if is_either(&self.flags, i) {
            self.n_buckets
        } else {
            i
        }
    }

    /// `kh_del`
    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !is_either(&self.flags, x) {
            set_del_true(&mut self.flags, x);
            self.size -= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn put_get_del_resize() {
        let mut h: KhMap<u32> = KhMap::new();
        for k in 0..1000u64 {
            let (i, r) = h.put(k * 7919);
            assert_eq!(r, Put::Empty);
            *h.val_mut(i) = k as u32;
        }
        for k in 0..1000u64 {
            let i = h.get(k * 7919);
            assert_ne!(i, h.end());
            assert_eq!(*h.val(i), k as u32);
        }
        for k in (0..1000u64).step_by(2) {
            let i = h.get(k * 7919);
            h.del(i);
        }
        assert_eq!(h.size(), 500);
        assert_eq!(h.get(0), h.end());
        let (_, r) = h.put(7919);
        assert_eq!(r, Put::Present);
        assert_eq!(h.live().count(), 500);
    }
}
