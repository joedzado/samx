//! htslib's `khash.h` (klib 0.2.8) for `KHASH_MAP_INIT_INT64(tcoord, int64_t)`.
//!
//! `ampliconstats` prints its template coordinate table in bucket order (without `-b`), so the
//! table must hold its keys in exactly the buckets khash would: same hash function, quadratic
//! probing, deletion marks, growth at 0.77 load and the in-place "kick-out" rehash.

const HASH_UPPER: f64 = 0.77;

/// `kh_int64_hash_func`
#[inline]
fn hash(key: u64) -> u32 {
    ((key >> 33) ^ key ^ (key << 11)) as u32
}

#[derive(Clone, Default, Debug)]
pub struct Map {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    /// Two bits per bucket: 2 = empty, 1 = deleted (as `__ac_isempty` / `__ac_isdel`).
    flags: Vec<u32>,
    keys: Vec<u64>,
    vals: Vec<i64>,
}

#[inline]
fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

#[inline]
fn flag(f: &[u32], i: u32) -> u32 {
    (f[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3
}

#[inline]
fn is_empty(f: &[u32], i: u32) -> bool {
    flag(f, i) & 2 != 0
}

#[inline]
fn is_del(f: &[u32], i: u32) -> bool {
    flag(f, i) & 1 != 0
}

#[inline]
fn is_either(f: &[u32], i: u32) -> bool {
    flag(f, i) != 0
}

#[inline]
fn set_isdel_true(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] |= 1 << ((i & 0xf) << 1);
}

#[inline]
fn set_isempty_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(2 << ((i & 0xf) << 1));
}

#[inline]
fn set_isboth_false(f: &mut [u32], i: u32) {
    f[(i >> 4) as usize] &= !(3 << ((i & 0xf) << 1));
}

fn roundup32(mut x: u32) -> u32 {
    x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

impl Map {
    pub fn new() -> Self {
        Self::default()
    }

    /// `kh_size`
    pub fn len(&self) -> u32 {
        self.size
    }

    pub fn is_empty(&self) -> bool {
        self.size == 0
    }

    /// `kh_end`
    pub fn end(&self) -> u32 {
        self.n_buckets
    }

    /// `kh_exist`
    pub fn exists(&self, i: u32) -> bool {
        !is_either(&self.flags, i)
    }

    pub fn key(&self, i: u32) -> u64 {
        self.keys[i as usize]
    }

    pub fn val(&self, i: u32) -> i64 {
        self.vals[i as usize]
    }

    pub fn val_mut(&mut self, i: u32) -> &mut i64 {
        &mut self.vals[i as usize]
    }

    /// `(bucket, key, value)` of every entry, in bucket order.
    pub fn iter(&self) -> impl Iterator<Item = (u32, u64, i64)> + '_ {
        (0..self.n_buckets)
            .filter(|&i| self.exists(i))
            .map(|i| (i, self.keys[i as usize], self.vals[i as usize]))
    }

    fn resize(&mut self, new_n_buckets: u32) {
        let mut new_n = roundup32(new_n_buckets);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (new_n as f64 * HASH_UPPER + 0.5) as u32 {
            return; // requested size is too small
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
            self.vals.resize(new_n as usize, 0);
        }
        let new_mask = new_n - 1;
        for j in 0..self.n_buckets {
            if is_either(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let mut val = self.vals[j as usize];
            set_isdel_true(&mut self.flags, j);
            loop {
                // kick-out process; sort of like in Cuckoo hashing
                let mut step = 0u32;
                let mut i = hash(key) & new_mask;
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
        if self.n_buckets > new_n {
            self.keys.truncate(new_n as usize);
            self.vals.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (self.n_buckets as f64 * HASH_UPPER + 0.5) as u32;
    }

    /// `kh_put`: the bucket and `ret` (0 present, 1 new, 2 reused a deleted bucket).
    pub fn put(&mut self, key: u64) -> (u32, i32) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                self.resize(self.n_buckets - 1); // clear "deleted" elements
            } else {
                self.resize(self.n_buckets + 1); // expand the hash table
            }
        }
        let mask = self.n_buckets - 1;
        let mut step = 0u32;
        let mut x = self.n_buckets;
        let mut site = self.n_buckets;
        let mut i = hash(key) & mask;
        if is_empty(&self.flags, i) {
            x = i;
        } else {
            let last = i;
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
                if is_empty(&self.flags, i) && site != self.n_buckets {
                    x = site;
                } else {
                    x = i;
                }
            }
        }
        if is_empty(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
            (x, 1)
        } else if is_del(&self.flags, x) {
            self.keys[x as usize] = key;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            (x, 2)
        } else {
            (x, 0)
        }
    }

    /// `kh_del`
    pub fn del(&mut self, x: u32) {
        if x != self.n_buckets && !is_either(&self.flags, x) {
            set_isdel_true(&mut self.flags, x);
            self.size -= 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn behaves_like_a_map() {
        let mut m = Map::new();
        let mut want = std::collections::HashMap::new();
        let mut s = 7u64;
        for n in 0..20000u64 {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let k = (s >> 40) % 3000;
            let (b, ret) = m.put(k);
            if ret == 0 {
                *m.val_mut(b) += 1;
            } else {
                *m.val_mut(b) = 1;
            }
            *want.entry(k).or_insert(0i64) += 1;
            if n % 7 == 0 {
                let (b, _) = m.put(k);
                m.del(b);
                want.remove(&k);
            }
        }
        let got: std::collections::HashMap<u64, i64> = m.iter().map(|(_, k, v)| (k, v)).collect();
        assert_eq!(got, want);
        assert_eq!(m.len() as usize, want.len());
    }

    #[test]
    fn bucket_order_of_small_table() {
        // 4 buckets: keys land at hash & 3.
        let mut m = Map::new();
        for k in [1u64, 2, 3] {
            m.put(k);
        }
        let order: Vec<u64> = m.iter().map(|(_, k, _)| k).collect();
        let mut want = vec![1u64, 2, 3];
        want.sort_by_key(|&k| hash(k) & 3);
        assert_eq!(order, want);
    }
}
