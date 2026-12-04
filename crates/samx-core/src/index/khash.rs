//! A port of htslib's `khash` map with `int` keys (`KHASH_MAP_INIT_INT(bin, bins_t)`).
//!
//! The order in which `samtools index` writes bins is the bucket order of this hash table, so
//! byte-identical BAI/CSI output needs the same table: identity hash, quadratic probing,
//! 0.77 load factor, power-of-two growth and the in-place "kick-out" rehash.

/// Chunks of one bin (`bins_t`): `loff` is the CSI linear offset, `list` the `(beg, end)` virtual
/// offsets.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bins {
    pub loff: u64,
    pub list: Vec<(u64, u64)>,
}

const HASH_UPPER: f64 = 0.77;

fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

fn round_up_pow2(mut x: u32) -> u32 {
    // kroundup32
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

fn upper(n: u32) -> u32 {
    (n as f64 * HASH_UPPER + 0.5) as u32
}

#[derive(Clone, Debug, Default)]
pub struct BinHash {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    keys: Vec<u32>,
    vals: Vec<Bins>,
}

fn is_empty(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
fn is_del(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
fn is_either(f: &[u32], i: u32) -> bool {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1 << ((i & 0xf) << 1);
}
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2 << ((i & 0xf) << 1));
}
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3 << ((i & 0xf) << 1));
}

impl BinHash {
    pub fn new() -> Self {
        Self::default()
    }

    /// `kh_end`: one past the last bucket.
    pub fn end(&self) -> u32 {
        self.n_buckets
    }

    /// `kh_size`: number of live entries.
    pub fn size(&self) -> u32 {
        self.size
    }

    /// `kh_exist`
    pub fn exists(&self, k: u32) -> bool {
        !is_either(&self.flags, k)
    }

    pub fn key(&self, k: u32) -> u32 {
        self.keys[k as usize]
    }

    pub fn val(&self, k: u32) -> &Bins {
        &self.vals[k as usize]
    }

    pub fn val_mut(&mut self, k: u32) -> &mut Bins {
        &mut self.vals[k as usize]
    }

    /// Live `(key, value)` pairs in bucket order (the order htslib writes them).
    pub fn iter(&self) -> impl Iterator<Item = (u32, &Bins)> {
        (0..self.n_buckets)
            .filter(|&k| self.exists(k))
            .map(|k| (self.keys[k as usize], &self.vals[k as usize]))
    }

    /// `kh_get`: bucket of `key`, or `end()` when absent.
    pub fn get(&self, key: u32) -> u32 {
        if self.n_buckets == 0 {
            return 0;
        }
        let mask = self.n_buckets - 1;
        let mut i = key & mask;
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

    fn resize(&mut self, new_n_buckets: u32) {
        let mut new_n_buckets = round_up_pow2(new_n_buckets);
        if new_n_buckets < 4 {
            new_n_buckets = 4;
        }
        if self.size >= upper(new_n_buckets) {
            return; // requested size is too small
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n_buckets)];
        if self.n_buckets < new_n_buckets {
            self.keys.resize(new_n_buckets as usize, 0);
            self.vals.resize_with(new_n_buckets as usize, Bins::default);
        }
        let new_mask = new_n_buckets - 1;
        for j in 0..self.n_buckets {
            if is_either(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let mut val = std::mem::take(&mut self.vals[j as usize]);
            set_isdel_true(&mut self.flags, j);
            loop {
                // kick-out process; sort of like in Cuckoo hashing
                let mut i = key & new_mask;
                let mut step = 0u32;
                while !is_empty(&new_flags, i) {
                    step += 1;
                    i = (i + step) & new_mask;
                }
                set_isempty_false(&mut new_flags, i);
                if i < self.n_buckets && !is_either(&self.flags, i) {
                    std::mem::swap(&mut self.keys[i as usize], &mut key);
                    std::mem::swap(&mut self.vals[i as usize], &mut val);
                    set_isdel_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    self.vals[i as usize] = val;
                    break;
                }
            }
        }
        if self.n_buckets > new_n_buckets {
            self.keys.truncate(new_n_buckets as usize);
            self.vals.truncate(new_n_buckets as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n_buckets;
        self.n_occupied = self.size;
        self.upper_bound = upper(self.n_buckets);
    }

    /// `kh_put`: bucket for `key` and whether it was newly inserted.
    pub fn put(&mut self, key: u32) -> (u32, bool) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                self.resize(self.n_buckets - 1); // clear "deleted" elements
            } else {
                self.resize(self.n_buckets + 1); // expand the hash table
            }
        }
        let mask = self.n_buckets - 1;
        let mut x;
        let mut site = self.n_buckets;
        x = self.n_buckets;
        let mut i = key & mask;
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
            self.vals[x as usize] = Bins::default();
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            (x, true)
        } else if is_del(&self.flags, x) {
            self.keys[x as usize] = key;
            self.vals[x as usize] = Bins::default();
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            (x, true)
        } else {
            (x, false)
        }
    }

    /// `kh_del`
    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !is_either(&self.flags, x) {
            set_isdel_true(&mut self.flags, x);
            self.size -= 1;
            self.vals[x as usize] = Bins::default();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn put_get_grow_delete() {
        let mut h = BinHash::new();
        for k in [4681u32, 37450, 0, 1, 9, 73, 585, 4682, 4690, 99999] {
            let (b, new) = h.put(k);
            assert!(new);
            h.val_mut(b).list.push((k as u64, 0));
        }
        assert_eq!(h.size(), 10);
        assert_eq!(h.end(), 16);
        for k in [4681u32, 37450, 0, 1, 9, 73, 585, 4682, 4690, 99999] {
            let b = h.get(k);
            assert_ne!(b, h.end());
            assert_eq!(h.val(b).list[0].0, k as u64);
        }
        assert_eq!(h.get(5), h.end());
        let (b, new) = h.put(73);
        assert!(!new);
        h.del(b);
        assert_eq!(h.get(73), h.end());
        assert_eq!(h.size(), 9);
        assert_eq!(h.iter().count(), 9);
    }
}
