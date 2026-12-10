//! `stats_isize.c`: the insert size histogram, dense (bounded by `-i`) or sparse (`-i 0` or less).

use std::collections::HashMap;

pub enum Isize {
    /// `inward`, `outward`, `other` counts for sizes `0..total`.
    Dense([Vec<u64>; 3]),
    /// Only sizes that were set to a non-zero value; `max` is the largest such key (from 0).
    Sparse {
        map: HashMap<i32, [u64; 3]>,
        max: i32,
    },
}

pub const IN: usize = 0;
pub const OUT: usize = 1;
pub const OTHER: usize = 2;

impl Isize {
    /// `init_isize_t(bound)`
    pub fn new(bound: i32) -> Self {
        if bound <= 0 {
            Isize::Sparse {
                map: HashMap::new(),
                max: 0,
            }
        } else {
            let n = bound as usize;
            Isize::Dense([vec![0; n], vec![0; n], vec![0; n]])
        }
    }

    pub fn nitems(&self) -> i32 {
        match self {
            Isize::Dense(d) => d[0].len() as i32,
            Isize::Sparse { max, .. } => max.wrapping_add(1),
        }
    }

    pub fn get(&self, at: i32, field: usize) -> u64 {
        match self {
            Isize::Dense(d) => usize::try_from(at)
                .ok()
                .and_then(|i| d[field].get(i))
                .copied()
                .unwrap_or(0),
            Isize::Sparse { map, .. } => map.get(&at).map_or(0, |r| r[field]),
        }
    }

    /// `sparse_set_f` / `dense_set_*`.
    pub fn set(&mut self, at: i32, field: usize, value: u64) {
        match self {
            Isize::Dense(d) => {
                // A negative size (|INT_MIN|) indexes before the array in C; nothing sane to do.
                if let Some(v) = usize::try_from(at).ok().and_then(|i| d[field].get_mut(i)) {
                    *v = value;
                }
            }
            Isize::Sparse { map, max } => {
                if let Some(r) = map.get_mut(&at) {
                    r[field] = value;
                } else if value != 0 {
                    let mut r = [0u64; 3];
                    r[field] = value;
                    map.insert(at, r);
                    *max = (*max).max(at);
                }
            }
        }
    }

    pub fn inc(&mut self, at: i32, field: usize) {
        match self {
            Isize::Dense(d) => {
                if let Some(v) = usize::try_from(at).ok().and_then(|i| d[field].get_mut(i)) {
                    *v += 1;
                }
            }
            Isize::Sparse { .. } => {
                let v = self.get(at, field) + 1;
                self.set(at, field, v);
            }
        }
    }
}
