//! A port of htslib's `KHASH_MAP_INIT_STR` table (`khash.h`: FNV-1a string hash, open addressing with
//! quadratic probing, 0.77 load, in-place "kick-out" rehash), keeping only what `samples` needs:
//! `kh_get`, `kh_put` and iteration in bucket order. `samples` prints a file's samples in that
//! order, so the bucket layout has to match exactly, including the order elements are re-placed
//! in when the table grows.

const HASH_UPPER: f64 = 0.77;

/// `__ac_FNV1a_hash_string` (what `kh_str_hash_func` is in htslib 1.25).
fn hash(s: &[u8]) -> u32 {
    let mut h: u32 = 2_166_136_261;
    for &b in s {
        h = (h ^ u32::from(b)).wrapping_mul(16_777_619);
    }
    h
}

fn fsize(m: u32) -> usize {
    if m < 16 { 1 } else { (m >> 4) as usize }
}

fn is_empty(flags: &[u32], i: u32) -> bool {
    (flags[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 2 != 0
}
fn is_del(flags: &[u32], i: u32) -> bool {
    (flags[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 1 != 0
}
fn is_either(flags: &[u32], i: u32) -> bool {
    (flags[(i >> 4) as usize] >> ((i & 0xf) << 1)) & 3 != 0
}
fn set_isempty_false(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] &= !(2u32 << ((i & 0xf) << 1));
}
fn set_isboth_false(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] &= !(3u32 << ((i & 0xf) << 1));
}
fn set_isdel_true(flags: &mut [u32], i: u32) {
    flags[(i >> 4) as usize] |= 1u32 << ((i & 0xf) << 1);
}

/// `kroundup32`
fn roundup32(x: u32) -> u32 {
    let mut x = x.wrapping_sub(1);
    x |= x >> 1;
    x |= x >> 2;
    x |= x >> 4;
    x |= x >> 8;
    x |= x >> 16;
    x.wrapping_add(1)
}

/// A set of strings that iterates like a `khash_t(str)`.
#[derive(Default)]
pub struct StrSet {
    n_buckets: u32,
    size: u32,
    n_occupied: u32,
    upper_bound: u32,
    flags: Vec<u32>,
    /// Bucket -> index into `names`.
    keys: Vec<u32>,
    names: Vec<Vec<u8>>,
}

impl StrSet {
    pub fn new() -> Self {
        Self::default()
    }

    /// `kh_get(...) != kh_end(...)`
    pub fn contains(&self, key: &[u8]) -> bool {
        if self.n_buckets == 0 {
            return false;
        }
        let mask = self.n_buckets - 1;
        let mut i = hash(key) & mask;
        let last = i;
        let mut step = 0;
        while !is_empty(&self.flags, i)
            && (is_del(&self.flags, i) || self.names[self.keys[i as usize] as usize] != key)
        {
            step += 1;
            i = i.wrapping_add(step) & mask;
            if i == last {
                return false;
            }
        }
        !is_either(&self.flags, i)
    }

    /// `kh_resize`
    fn resize(&mut self, new_n_buckets: u32) {
        let max_n_buckets: u32 = 1 << 31;
        if new_n_buckets > max_n_buckets {
            return;
        }
        let mut new_n = roundup32(new_n_buckets);
        if new_n < 4 {
            new_n = 4;
        }
        if self.size >= (f64::from(new_n) * HASH_UPPER + 0.5) as u32 {
            // requested size is too small
            return;
        }
        let mut new_flags = vec![0xaaaa_aaaau32; fsize(new_n)];
        if self.n_buckets < new_n {
            self.keys.resize(new_n as usize, 0);
        }
        let old_n = self.n_buckets;
        for j in 0..old_n {
            if is_either(&self.flags, j) {
                continue;
            }
            let mut key = self.keys[j as usize];
            let new_mask = new_n - 1;
            set_isdel_true(&mut self.flags, j);
            loop {
                let mut step = 0u32;
                let mut i = hash(&self.names[key as usize]) & new_mask;
                while !is_empty(&new_flags, i) {
                    step += 1;
                    i = i.wrapping_add(step) & new_mask;
                }
                set_isempty_false(&mut new_flags, i);
                if i < old_n && !is_either(&self.flags, i) {
                    // kick out the existing element
                    std::mem::swap(&mut self.keys[i as usize], &mut key);
                    set_isdel_true(&mut self.flags, i);
                } else {
                    self.keys[i as usize] = key;
                    break;
                }
            }
        }
        if old_n > new_n {
            self.keys.truncate(new_n as usize);
        }
        self.flags = new_flags;
        self.n_buckets = new_n;
        self.n_occupied = self.size;
        self.upper_bound = (f64::from(new_n) * HASH_UPPER + 0.5) as u32;
    }

    /// `kh_put`: adds `key` unless it is there already.
    pub fn insert(&mut self, key: &[u8]) {
        if self.n_occupied >= self.upper_bound {
            if self.n_buckets > (self.size << 1) {
                self.resize(self.n_buckets.wrapping_sub(1));
            } else {
                self.resize(self.n_buckets.wrapping_add(1));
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
                && (is_del(&self.flags, i) || self.names[self.keys[i as usize] as usize] != key)
            {
                if is_del(&self.flags, i) {
                    site = i;
                }
                step += 1;
                i = i.wrapping_add(step) & mask;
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
            self.names.push(key.to_vec());
            self.keys[x as usize] = (self.names.len() - 1) as u32;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
            self.n_occupied += 1;
        } else if is_del(&self.flags, x) {
            self.names.push(key.to_vec());
            self.keys[x as usize] = (self.names.len() - 1) as u32;
            set_isboth_false(&mut self.flags, x);
            self.size += 1;
        }
        // else: present; keys[x] is left alone
    }

    /// The keys in bucket order (`kh_begin` .. `kh_end` with `kh_exist`).
    pub fn iter(&self) -> impl Iterator<Item = &[u8]> {
        (0..self.n_buckets)
            .filter(|&i| !is_either(&self.flags, i))
            .map(|i| self.names[self.keys[i as usize] as usize].as_slice())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn order(keys: &[&str]) -> Vec<String> {
        let mut s = StrSet::new();
        for k in keys {
            if !s.contains(k.as_bytes()) {
                s.insert(k.as_bytes());
            }
        }
        s.iter()
            .map(|k| String::from_utf8(k.to_vec()).unwrap())
            .collect()
    }

    #[test]
    fn fnv1a() {
        assert_eq!(hash(b""), 0x811c_9dc5);
        assert_eq!(hash(b"a"), 0xe40c_292c);
        assert_eq!(hash(b"foobar"), 0xbf9c_f968);
    }

    #[test]
    fn duplicates_are_ignored() {
        assert_eq!(order(&["b", "a", "b", "a"]).len(), 2);
    }

    #[test]
    fn grows_and_keeps_every_key() {
        let keys: Vec<String> = (0..300).map(|i| format!("sample{i}")).collect();
        let refs: Vec<&str> = keys.iter().map(String::as_str).collect();
        let got = order(&refs);
        assert_eq!(got.len(), 300);
        let mut sorted = got.clone();
        sorted.sort();
        let mut want = keys.clone();
        want.sort();
        assert_eq!(sorted, want);
    }
}
