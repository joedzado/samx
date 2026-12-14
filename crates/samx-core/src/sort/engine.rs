//! The in-memory batch, the block sort and the k-way merge.
//!
//! samtools sorts each block with `ks_mergesort` (or the stable `ks_radixsort` for coordinate
//! order) and merges with a klib heap whose ties go to the earlier source. Both are replayed here
//! step for step, so the output matches samtools even where a comparison is not a consistent
//! order (NaN tag values, integers beyond 2^53 against floats), and nothing can panic on one.

use std::cmp::Ordering;
use std::path::PathBuf;

use super::SortError;
use super::input::TempReader;
use super::order::Order;
use super::record::{RawRecord, ReadError};

const PAGE: usize = 1 << 22;

/// Record bytes in fixed pages, so growing never copies what is already stored.
#[derive(Default)]
pub(super) struct Arena {
    pages: Vec<Vec<u8>>,
    /// Pages in use (pages beyond are kept allocated for reuse).
    used: usize,
}

impl Arena {
    pub(super) fn push(&mut self, rec: &[u8]) -> (u32, u32) {
        let fits = self.used > 0 && {
            let p = &self.pages[self.used - 1];
            p.capacity() - p.len() >= rec.len()
        };
        if !fits {
            if self.used == self.pages.len() {
                self.pages.push(Vec::with_capacity(PAGE.max(rec.len())));
            } else if self.pages[self.used].capacity() < rec.len() {
                self.pages[self.used] = Vec::with_capacity(rec.len());
            }
            self.used += 1;
        }
        let page = self.used - 1;
        let p = &mut self.pages[page];
        let off = p.len();
        p.extend_from_slice(rec);
        (page as u32, off as u32)
    }

    #[inline]
    pub(super) fn get(&self, page: u32, off: u32, len: u32) -> &[u8] {
        &self.pages[page as usize][off as usize..(off + len) as usize]
    }

    pub(super) fn clear(&mut self) {
        for p in &mut self.pages[..self.used] {
            p.clear();
        }
        self.used = 0;
    }

    pub(super) fn shrink_unused(&mut self) {
        self.pages.truncate(self.used);
    }

    pub(super) fn free(&mut self) {
        self.pages = Vec::new();
        self.used = 0;
    }
}

#[derive(Clone, Copy)]
pub(super) struct Entry<K> {
    pub key: K,
    pub page: u32,
    pub off: u32,
    pub len: u32,
}

pub(super) struct Batch<K> {
    pub arena: Arena,
    pub entries: Vec<Entry<K>>,
}

impl<K> Batch<K> {
    pub(super) fn new() -> Self {
        Self {
            arena: Arena::default(),
            entries: Vec::new(),
        }
    }

    pub(super) fn push(&mut self, key: K, rec: &[u8]) {
        let (page, off) = self.arena.push(rec);
        self.entries.push(Entry {
            key,
            page,
            off,
            len: rec.len() as u32,
        });
    }

    #[inline]
    pub(super) fn rec(&self, e: &Entry<K>) -> &[u8] {
        self.arena.get(e.page, e.off, e.len)
    }

    pub(super) fn clear(&mut self) {
        self.entries.clear();
        self.arena.clear();
    }

    pub(super) fn shrink_unused(&mut self) {
        self.arena.shrink_unused();
    }

    pub(super) fn free(&mut self) {
        self.entries = Vec::new();
        self.arena.free();
    }
}

/// klib's `ks_mergesort` (bottom-up, stable), replayed comparison for comparison.
pub(crate) fn ks_mergesort<T: Copy>(v: &mut [T], lt: impl Fn(&T, &T) -> bool) {
    let n = v.len();
    if n < 2 {
        return;
    }
    let mut tmp: Vec<T> = v.to_vec();
    let mut a: &mut [T] = v;
    let mut b: &mut [T] = &mut tmp;
    let mut curr = 0;
    let mut shift = 0;
    while (1usize << shift) < n {
        if shift == 0 {
            let mut i = 0;
            while i < n {
                if i == n - 1 {
                    b[i] = a[i];
                } else if lt(&a[i + 1], &a[i]) {
                    b[i] = a[i + 1];
                    b[i + 1] = a[i];
                } else {
                    b[i] = a[i];
                    b[i + 1] = a[i + 1];
                }
                i += 2;
            }
        } else {
            let step = 1usize << shift;
            let mut i = 0;
            while i < n {
                let (ea, eb) = if n < i + step {
                    (n, 0)
                } else {
                    (i + step, n.min(i + (step << 1)))
                };
                let (mut j, mut k, mut p) = (i, i + step, i);
                while j < ea && k < eb {
                    if lt(&a[k], &a[j]) {
                        b[p] = a[k];
                        k += 1;
                    } else {
                        b[p] = a[j];
                        j += 1;
                    }
                    p += 1;
                }
                while j < ea {
                    b[p] = a[j];
                    p += 1;
                    j += 1;
                }
                while k < eb {
                    b[p] = a[k];
                    p += 1;
                    k += 1;
                }
                i += step << 1;
            }
        }
        std::mem::swap(&mut a, &mut b);
        curr ^= 1;
        shift += 1;
    }
    if curr == 1 {
        // `a` is the scratch buffer holding the result, `b` the caller's slice.
        b.copy_from_slice(a);
    }
}

/// `sort_blocks`: sort `entries` in `n_threads` contiguous chunks (one when there are fewer
/// than 64 records per thread); returns the chunk boundaries.
pub(super) fn sort_blocks<O: Order>(
    o: &O,
    batch: &mut Batch<O::Key>,
    n_threads: usize,
) -> Vec<(usize, usize)> {
    let arena = &batch.arena;
    let entries = &mut batch.entries[..];
    let k = entries.len();
    let n = if k < n_threads * 64 { 1 } else { n_threads };
    let mut bounds = Vec::with_capacity(n);
    let (mut pos, mut rest) = (0, k);
    for i in 0..n {
        let len = rest / (n - i);
        bounds.push((pos, pos + len));
        pos += len;
        rest -= len;
    }
    let sort = |chunk: &mut [Entry<O::Key>]| {
        let cmp = |a: &Entry<O::Key>, b: &Entry<O::Key>| {
            o.cmp(
                arena.get(a.page, a.off, a.len),
                &a.key,
                arena.get(b.page, b.off, b.len),
                &b.key,
            )
        };
        if O::TOTAL {
            // ks_radixsort is stable and the key is a total order: any stable sort agrees.
            chunk.sort_by(cmp);
        } else {
            ks_mergesort(chunk, |a, b| cmp(a, b) == Ordering::Less);
        }
    };
    if n == 1 {
        sort(entries);
    } else {
        std::thread::scope(|s| {
            let mut rest: &mut [Entry<O::Key>] = entries;
            for &(a, b) in &bounds {
                let (chunk, tail) = rest.split_at_mut(b - a);
                rest = tail;
                s.spawn(move || sort(chunk));
            }
        });
    }
    bounds
}

/// A pull-style record source (used by `merge`: each input is read, and its records translated,
/// behind this).
pub(super) trait DynSource {
    /// The next record into `rec`; `Ok(false)` at the end.
    fn next(&mut self, rec: &mut Vec<u8>) -> Result<bool, SortError>;
}

pub(super) enum Source<'a, K> {
    Mem {
        entries: &'a [Entry<K>],
        at: usize,
    },
    File {
        name: PathBuf,
        reader: Box<TempReader>,
        rec: Vec<u8>,
        key: Option<K>,
    },
    Dyn {
        reader: Box<dyn DynSource + 'a>,
        rec: Vec<u8>,
        key: Option<K>,
    },
}

/// A `heap1_t`: the source and the serial number of the record it holds.
#[derive(Clone, Copy)]
struct HeapEnt {
    src: usize,
    idx: u64,
}

/// `bam_merge_simple`: a klib heap over all sources (temporary files first, then in-memory
/// chunks) in which exhausted sources sink to the bottom.
pub(super) struct Merger<'a, O: Order> {
    o: &'a O,
    arena: &'a Arena,
    srcs: Vec<Source<'a, O::Key>>,
    next_idx: u64,
}

impl<'a, O: Order> Merger<'a, O> {
    pub(super) fn new(o: &'a O, arena: &'a Arena, srcs: Vec<Source<'a, O::Key>>) -> Self {
        Self {
            o,
            arena,
            srcs,
            next_idx: 0,
        }
    }

    fn head(&self, i: usize) -> Option<(&[u8], &O::Key)> {
        match &self.srcs[i] {
            Source::Mem { entries, at } => entries
                .get(*at)
                .map(|e| (self.arena.get(e.page, e.off, e.len), &e.key)),
            Source::File { rec, key, .. } | Source::Dyn { rec, key, .. } => {
                key.as_ref().map(|k| (&rec[..], k))
            }
        }
    }

    /// `heap_lt`: true when `x` belongs below `y` (later in the output).
    fn heap_lt(&self, x: HeapEnt, y: HeapEnt) -> bool {
        let Some((ra, ka)) = self.head(x.src) else {
            return true;
        };
        let Some((rb, kb)) = self.head(y.src) else {
            return false;
        };
        match self.o.cmp(ra, ka, rb, kb) {
            Ordering::Greater => true,
            Ordering::Less => false,
            Ordering::Equal => x.src > y.src || (x.src == y.src && x.idx > y.idx),
        }
    }

    /// `ks_heapadjust`
    fn adjust(&self, heap: &mut [HeapEnt], mut i: usize) {
        let n = heap.len();
        let tmp = heap[i];
        let mut k = i;
        loop {
            k = (k << 1) + 1;
            if k >= n {
                break;
            }
            if k != n - 1 && self.heap_lt(heap[k], heap[k + 1]) {
                k += 1;
            }
            if self.heap_lt(heap[k], tmp) {
                break;
            }
            heap[i] = heap[k];
            i = k;
        }
        heap[i] = tmp;
    }

    /// `heap_add_read`: load the next record of source `i` (`first` for the initial read);
    /// returns the record's serial number.
    fn load(&mut self, i: usize, first: bool) -> Result<u64, SortError> {
        let loaded = match &mut self.srcs[i] {
            Source::Mem { entries, at } => {
                if !first {
                    *at += 1;
                }
                *at < entries.len()
            }
            Source::File {
                name,
                reader,
                rec,
                key,
            } => match reader.next(rec) {
                Ok(true) => {
                    *key = Some(self.o.key(rec).map_err(SortError::raw)?);
                    true
                }
                Ok(false) => {
                    *key = None;
                    false
                }
                Err(ReadError(m)) => {
                    return Err(SortError::raw(m).then_sort(format!(
                        "Error reading \"{}\" : Invalid argument",
                        name.display()
                    )));
                }
            },
            Source::Dyn { reader, rec, key } => {
                if reader.next(rec)? {
                    *key = Some(self.o.key(rec).map_err(SortError::raw)?);
                    true
                } else {
                    *key = None;
                    false
                }
            }
        };
        let idx = self.next_idx;
        if loaded {
            self.next_idx += 1;
        }
        Ok(idx)
    }

    /// Merge all sources, calling `out` with each record in order.
    pub(super) fn run(
        self,
        mut out: impl FnMut(&[u8]) -> Result<(), SortError>,
    ) -> Result<(), SortError> {
        self.run_with_src(|_, rec| out(rec))
    }

    /// [`Merger::run`], also telling `out` which source (by position) each record came from.
    pub(super) fn run_with_src(
        mut self,
        mut out: impl FnMut(usize, &[u8]) -> Result<(), SortError>,
    ) -> Result<(), SortError> {
        let mut heap = Vec::with_capacity(self.srcs.len());
        for i in 0..self.srcs.len() {
            let idx = self.load(i, true)?;
            heap.push(HeapEnt { src: i, idx });
        }
        // ks_heapmake
        for i in (1..=heap.len() >> 1).rev() {
            self.adjust(&mut heap, i - 1);
        }
        while let Some(&top) = heap.first() {
            let Some((rec, _)) = self.head(top.src) else {
                break;
            };
            // samtools keeps POS+1 in a 63-bit heap field whose all-ones value marks an
            // exhausted source: a record at POS -2 reaching the top ends the merge, silently
            // dropping it and everything after it.
            if rec.pos() == -2 {
                break;
            }
            out(top.src, rec)?;
            heap[0].idx = self.load(top.src, false)?;
            self.adjust(&mut heap, 0);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mergesort_is_stable() {
        for n in 0..70usize {
            let mut v: Vec<(u32, usize)> = (0..n).map(|i| (((i * 7919) % 5) as u32, i)).collect();
            let mut want = v.clone();
            want.sort_by_key(|x| x.0);
            ks_mergesort(&mut v, |a, b| a.0 < b.0);
            assert_eq!(v, want, "n={n}");
        }
    }

    #[test]
    fn mergesort_survives_inconsistent_order() {
        let mut v: Vec<u32> = (0..100).map(|i| (i * 37) % 11).collect();
        ks_mergesort(&mut v, |a, b| (a ^ b) & 1 == 1);
        assert_eq!(v.len(), 100);
    }
}
