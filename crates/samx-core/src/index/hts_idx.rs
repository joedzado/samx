//! A port of htslib 1.25's `hts_idx_t` builder (`hts_idx_init`, `hts_idx_push`,
//! `hts_idx_finish`, `idx_save_core`) for BAI and CSI.

use super::khash::BinHash;

/// Bins merge into their parent when their chunks span less than this many compressed bytes.
const HTS_MIN_MARKER_DIST: u64 = 0x10000;
const UNSET_BIN: u32 = 0xffff_ffff;

/// Index flavour.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IdxFormat {
    Bai,
    Csi,
}

/// `hts_bin_first(l)`
pub fn bin_first(l: i32) -> i32 {
    ((1i64 << (3 * l)) - 1) as i32 / 7
}

/// `hts_bin_parent(b)`
pub fn bin_parent(b: i32) -> i32 {
    (b - 1) >> 3
}

/// `hts_bin_level`
pub fn bin_level(bin: i32) -> i32 {
    let mut l = 0;
    let mut b = bin;
    while b != 0 {
        l += 1;
        b = bin_parent(b);
    }
    l
}

/// `hts_bin_bot`: first linear-index window of `bin`.
pub fn bin_bot(bin: i32, n_lvls: i32) -> i64 {
    let l = bin_level(bin);
    ((bin - bin_first(l)) as i64) << ((n_lvls - l) * 3)
}

/// `hts_bin_maxpos`: 0-based exclusive maximum position of a binning scheme.
pub fn bin_maxpos(min_shift: i32, n_lvls: i32) -> i64 {
    1i64 << (min_shift + n_lvls * 3)
}

/// `hts_reg2bin`
pub fn reg2bin(beg: i64, end: i64, min_shift: i32, n_lvls: i32) -> i32 {
    let mut s = min_shift;
    let mut t = ((1i64 << (n_lvls * 3)) - 1) / 7;
    let end = end - 1;
    let mut l = n_lvls;
    while l > 0 {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as i32;
        }
        l -= 1;
        s += 3;
        t -= 1i64 << (l * 3);
    }
    0
}

/// `hts_adjust_csi_settings`: grow the number of levels (or, when 9 levels are not enough, the
/// minimum shift) so the longest reference fits. Returns the warning htslib logs when it has to
/// change `min_shift`.
pub fn adjust_csi_settings(
    max_len_in: i64,
    min_shift: &mut i32,
    n_lvls: &mut i32,
) -> Option<String> {
    const MAX_N_LVLS: i32 = 9;
    let max_len = max_len_in + 256;
    if max_len <= bin_maxpos(*min_shift, MAX_N_LVLS) {
        let mut maxpos = bin_maxpos(*min_shift, *n_lvls);
        while max_len > maxpos {
            *n_lvls += 1;
            maxpos *= 8;
        }
        None
    } else {
        let from = *min_shift;
        let mut ms = *min_shift;
        let mut maxpos = bin_maxpos(ms, MAX_N_LVLS);
        while max_len > maxpos {
            ms += 1;
            maxpos *= 2;
        }
        *n_lvls = MAX_N_LVLS;
        *min_shift = ms;
        Some(format!(
            "Adjusted min_shift from {from} to {ms} due to longest reference of {max_len_in} bases."
        ))
    }
}

/// The linear index of one reference, stored as runs of equal offsets.
///
/// htslib keeps one `uint64_t` per `2^min_shift` window; with a small CSI `min_shift` and long
/// references that is gigabytes. Records arrive sorted by start, so every window below the
/// furthest end seen so far that lies at or after the current start is already set, and the
/// assigned windows form disjoint runs in increasing order (gaps stay unset, `-1`).
#[derive(Clone, Debug, Default)]
struct Lidx {
    /// `(first window, last window, offset)`, increasing, non-overlapping.
    runs: Vec<(i64, i64, u64)>,
    /// `lidx->n`: one past the last window touched.
    n: i64,
}

impl Lidx {
    /// `insert_to_l`
    fn insert(&mut self, beg: i64, end: i64, offset: u64, min_shift: i32) {
        let b = beg >> min_shift;
        let e = (end - 1) >> min_shift;
        let filled = self.runs.last().map_or(-1, |r| r.1);
        let from = b.max(filled + 1);
        if from <= e {
            if let Some(last) = self.runs.last_mut()
                && last.1 + 1 == from
                && last.2 == offset
            {
                last.1 = e;
            } else {
                self.runs.push((from, e, offset));
            }
        }
        if self.n < e + 1 {
            self.n = e + 1;
        }
    }

    /// Offset of window `w` after `update_loff`'s back-fill (an unset window takes the next set
    /// one's offset). `w` must be below `n`.
    fn offset(&self, w: i64) -> u64 {
        let i = self.runs.partition_point(|r| r.1 < w);
        self.runs[i].2
    }

    /// The back-filled BAI linear index.
    fn expand(&self) -> Vec<u64> {
        let mut out = Vec::with_capacity(self.n as usize);
        let mut w = 0i64;
        for &(_, e, off) in &self.runs {
            while w <= e {
                out.push(off);
                w += 1;
            }
        }
        out
    }
}

#[derive(Clone, Debug)]
struct State {
    last_bin: u32,
    save_bin: u32,
    last_coor: i64,
    last_tid: i32,
    save_tid: i32,
    finished: bool,
    last_off: u64,
    save_off: u64,
    off_beg: u64,
    off_end: u64,
    n_mapped: u64,
    n_unmapped: u64,
}

/// An index under construction (`hts_idx_t`).
#[derive(Clone, Debug)]
pub struct HtsIdx {
    fmt: IdxFormat,
    min_shift: i32,
    n_lvls: i32,
    n_bins: i32,
    bidx: Vec<Option<BinHash>>,
    lidx: Vec<Lidx>,
    /// CSI `loff` per bin is filled by `finish` from the linear index.
    n_no_coor: u64,
    z: State,
}

impl HtsIdx {
    /// `hts_idx_init`
    pub fn new(n: usize, fmt: IdxFormat, offset0: u64, min_shift: i32, n_lvls: i32) -> Self {
        Self {
            fmt,
            min_shift,
            n_lvls,
            n_bins: (((1i64 << (3 * n_lvls + 3)) - 1) / 7) as i32,
            bidx: vec![None; n],
            lidx: vec![Lidx::default(); n],
            n_no_coor: 0,
            z: State {
                last_bin: UNSET_BIN,
                save_bin: UNSET_BIN,
                last_coor: 0xffff_ffff,
                last_tid: -1,
                save_tid: -1,
                finished: false,
                last_off: offset0,
                save_off: offset0,
                off_beg: offset0,
                off_end: offset0,
                n_mapped: 0,
                n_unmapped: 0,
            },
        }
    }

    pub fn format(&self) -> IdxFormat {
        self.fmt
    }

    pub fn min_shift(&self) -> i32 {
        self.min_shift
    }

    pub fn n_lvls(&self) -> i32 {
        self.n_lvls
    }

    fn meta_bin(&self) -> u32 {
        (self.n_bins + 1) as u32
    }

    fn insert_to_b(&mut self, tid: i32, bin: u32, beg: u64, end: u64) {
        let Some(Some(h)) = usize::try_from(tid).ok().and_then(|t| self.bidx.get_mut(t)) else {
            return;
        };
        let (k, _) = h.put(bin);
        h.val_mut(k).list.push((beg, end));
    }

    /// `hts_idx_check_range` fails: [`Self::push`] would refuse the record for its position.
    pub fn out_of_range(&self, tid: i32, beg: i64, end: i64) -> bool {
        let maxpos = bin_maxpos(self.min_shift, self.n_lvls);
        tid >= 0 && (beg > maxpos || end > maxpos)
    }

    /// `hts_idx_push`. `offset` is the virtual offset just past the record; the record's start is
    /// the previous push's `offset` (or `offset0`). Errors carry htslib's message.
    pub fn push(
        &mut self,
        tid: i32,
        mut beg: i64,
        mut end: i64,
        offset: u64,
        is_mapped: bool,
    ) -> Result<(), String> {
        if tid < 0 {
            beg = -1;
            end = 0;
        }
        // hts_idx_check_range
        let maxpos = bin_maxpos(self.min_shift, self.n_lvls);
        if !(tid < 0 || (beg <= maxpos && end <= maxpos)) {
            return Err(match self.fmt {
                IdxFormat::Csi => format!(
                    "[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a csi index \
                     with these parameters. Please use a larger min_shift or depth"
                ),
                IdxFormat::Bai => format!(
                    "[E::hts_idx_check_range] Region {beg}..{end} cannot be stored in a bai \
                     index. Try using a csi index"
                ),
            });
        }
        if tid >= 0 && tid as usize >= self.bidx.len() {
            self.bidx.resize(tid as usize + 1, None);
            self.lidx.resize(tid as usize + 1, Lidx::default());
        }
        if self.z.finished {
            return Ok(());
        }
        if self.z.last_tid != tid || (self.z.last_tid >= 0 && tid < 0) {
            // change of chromosome
            if tid >= 0 && self.n_no_coor != 0 {
                return Err(format!(
                    "[E::hts_idx_push] NO_COOR reads not in a single block at the end {tid} {}",
                    self.z.last_tid
                ));
            }
            if tid >= 0 && self.bidx[tid as usize].is_some() {
                return Err("[E::hts_idx_push] Chromosome blocks not continuous".into());
            }
            self.z.last_tid = tid;
            self.z.last_bin = UNSET_BIN;
        } else if tid >= 0 && self.z.last_coor > beg {
            return Err(format!(
                "[E::hts_idx_push] Unsorted positions on sequence #{}: {} followed by {}",
                tid + 1,
                self.z.last_coor + 1,
                beg + 1
            ));
        }
        if end < beg {
            return Err(format!(
                "[E::hts_idx_push] Invalid record on sequence #{}: end {end} < begin {}",
                tid + 1,
                beg + 1
            ));
        }
        if tid >= 0 {
            let t = tid as usize;
            if self.bidx[t].is_none() {
                self.bidx[t] = Some(BinHash::new());
            }
            // shoehorn [-1,0) (VCF POS=0) into the leftmost bottom-level bin
            if beg < 0 {
                beg = 0;
            }
            if end <= 0 {
                end = 1;
            }
            let last_off = self.z.last_off;
            self.lidx[t].insert(beg, end, last_off, self.min_shift);
        } else {
            self.n_no_coor += 1;
        }
        let bin = reg2bin(beg, end, self.min_shift, self.n_lvls);
        if self.z.last_bin as i32 != bin {
            // then possibly write the binning index
            if self.z.save_bin != UNSET_BIN {
                let (t, b, s, e) = (
                    self.z.save_tid,
                    self.z.save_bin,
                    self.z.save_off,
                    self.z.last_off,
                );
                self.insert_to_b(t, b, s, e);
            }
            if self.z.last_bin == UNSET_BIN && self.z.save_bin != UNSET_BIN {
                // change of chr; keep meta information
                self.z.off_end = self.z.last_off;
                let (t, m) = (self.z.save_tid, self.meta_bin());
                let (ob, oe) = (self.z.off_beg, self.z.off_end);
                self.insert_to_b(t, m, ob, oe);
                let (nm, nu) = (self.z.n_mapped, self.z.n_unmapped);
                self.insert_to_b(t, m, nm, nu);
                self.z.n_mapped = 0;
                self.z.n_unmapped = 0;
                self.z.off_beg = self.z.off_end;
            }
            self.z.save_off = self.z.last_off;
            self.z.save_bin = bin as u32;
            self.z.last_bin = bin as u32;
            self.z.save_tid = tid;
        }
        if is_mapped {
            self.z.n_mapped += 1;
        } else {
            self.z.n_unmapped += 1;
        }
        self.z.last_off = offset;
        self.z.last_coor = beg;
        Ok(())
    }

    /// `hts_idx_finish`
    pub fn finish(&mut self, final_offset: u64) {
        if self.z.finished {
            return;
        }
        if self.z.save_tid >= 0 {
            let (t, b, s) = (self.z.save_tid, self.z.save_bin, self.z.save_off);
            self.insert_to_b(t, b, s, final_offset);
            let m = self.meta_bin();
            let ob = self.z.off_beg;
            self.insert_to_b(t, m, ob, final_offset);
            let (nm, nu) = (self.z.n_mapped, self.z.n_unmapped);
            self.insert_to_b(t, m, nm, nu);
        }
        for i in 0..self.bidx.len() {
            self.update_loff(i);
            self.compress_binning(i);
        }
        self.z.finished = true;
    }

    fn update_loff(&mut self, i: usize) {
        let n_bins = self.n_bins;
        let n_lvls = self.n_lvls;
        let lidx = &self.lidx[i];
        let Some(bidx) = self.bidx[i].as_mut() else {
            return;
        };
        for k in 0..bidx.end() {
            if !bidx.exists(k) {
                continue;
            }
            let key = bidx.key(k);
            let loff = if (key as i64) < n_bins as i64 {
                let bot = bin_bot(key as i32, n_lvls);
                // disable linear index if bot_bin out of bounds
                if bot < lidx.n { lidx.offset(bot) } else { 0 }
            } else {
                0
            };
            bidx.val_mut(k).loff = loff;
        }
    }

    fn compress_binning(&mut self, i: usize) {
        let n_bins = self.n_bins as u32;
        let n_lvls = self.n_lvls;
        let Some(bidx) = self.bidx[i].as_mut() else {
            return;
        };
        // merge a bin to its parent if the bin is too small
        for l in (1..=n_lvls).rev() {
            let start = bin_first(l) as u32;
            for k in 0..bidx.end() {
                if !bidx.exists(k) {
                    continue;
                }
                let key = bidx.key(k);
                if key >= n_bins || key < start {
                    continue;
                }
                {
                    let p = bidx.val_mut(k);
                    if l < n_lvls && p.list.len() > 1 {
                        p.list.sort_by_key(|c| c.0);
                    }
                }
                let p = bidx.val(k);
                if p.list.is_empty() {
                    continue;
                }
                let span = (p.list[p.list.len() - 1].1 >> 16).wrapping_sub(p.list[0].0 >> 16);
                if span < HTS_MIN_MARKER_DIST {
                    let kp = bidx.get(bin_parent(key as i32) as u32);
                    if kp == bidx.end() {
                        continue;
                    }
                    let moved = std::mem::take(&mut bidx.val_mut(k).list);
                    bidx.val_mut(kp).list.extend(moved);
                    bidx.del(k);
                }
            }
        }
        let k = bidx.get(0);
        if k != bidx.end() {
            bidx.val_mut(k).list.sort_by_key(|c| c.0);
        }
        // merge adjacent chunks that start from the same BGZF block
        for k in 0..bidx.end() {
            if !bidx.exists(k) || bidx.key(k) >= n_bins {
                continue;
            }
            let p = &mut bidx.val_mut(k).list;
            if p.len() <= 1 {
                continue;
            }
            let mut m = 0usize;
            for l in 1..p.len() {
                if p[m].1 >> 16 >= p[l].0 >> 16 {
                    if p[m].1 < p[l].1 {
                        p[m].1 = p[l].1;
                    }
                } else {
                    m += 1;
                    p[m] = p[l];
                }
            }
            p.truncate(m + 1);
        }
    }

    /// The uncompressed index file contents (`hts_idx_write_out`). CSI files are then BGZF
    /// compressed by the caller.
    pub fn serialize(&self) -> Vec<u8> {
        let mut out = Vec::new();
        let csi = self.fmt == IdxFormat::Csi;
        if csi {
            out.extend_from_slice(b"CSI\x01");
            out.extend_from_slice(&self.min_shift.to_le_bytes());
            out.extend_from_slice(&self.n_lvls.to_le_bytes());
            out.extend_from_slice(&0u32.to_le_bytes()); // l_meta
        } else {
            out.extend_from_slice(b"BAI\x01");
        }
        out.extend_from_slice(&(self.bidx.len() as i32).to_le_bytes());
        for (bidx, lidx) in self.bidx.iter().zip(&self.lidx) {
            match bidx {
                None => out.extend_from_slice(&0i32.to_le_bytes()),
                Some(h) => {
                    out.extend_from_slice(&(h.size() as i32).to_le_bytes());
                    for (key, p) in h.iter() {
                        out.extend_from_slice(&key.to_le_bytes());
                        if csi {
                            out.extend_from_slice(&p.loff.to_le_bytes());
                        }
                        out.extend_from_slice(&(p.list.len() as i32).to_le_bytes());
                        for &(u, v) in &p.list {
                            out.extend_from_slice(&u.to_le_bytes());
                            out.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                }
            }
            if !csi {
                let lin = lidx.expand();
                out.extend_from_slice(&(lin.len() as i32).to_le_bytes());
                for off in lin {
                    out.extend_from_slice(&off.to_le_bytes());
                }
            }
        }
        out.extend_from_slice(&self.n_no_coor.to_le_bytes());
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins() {
        assert_eq!(reg2bin(0, 1, 14, 5), 4681);
        assert_eq!(reg2bin(-1, 0, 14, 5), 4680);
        assert_eq!(reg2bin(0, 1 << 14, 14, 5), 4681);
        assert_eq!(reg2bin(0, (1 << 14) + 1, 14, 5), 585);
        assert_eq!(reg2bin(0, 1 << 29, 14, 5), 0);
        assert_eq!(bin_first(5), 4681);
        assert_eq!(bin_level(4681), 5);
        assert_eq!(bin_bot(585, 5), 0);
        assert_eq!(bin_bot(4682, 5), 1);
        assert_eq!(bin_maxpos(14, 5), 1 << 29);
        let (mut ms, mut nl) = (14, 0);
        assert!(adjust_csi_settings(1000, &mut ms, &mut nl).is_none());
        assert_eq!((ms, nl), (14, 0));
        let (mut ms, mut nl) = (14, 0);
        adjust_csi_settings(536_870_912, &mut ms, &mut nl);
        assert_eq!((ms, nl), (14, 6));
        let (mut ms, mut nl) = (1, 0);
        assert!(adjust_csi_settings(1 << 30, &mut ms, &mut nl).is_some());
        assert_eq!((ms, nl), (4, 9));
    }

    #[test]
    fn linear_runs() {
        let mut l = Lidx::default();
        l.insert(0, 100, 10, 14);
        l.insert(5, 40000, 20, 14);
        l.insert(100000, 100001, 30, 14);
        assert_eq!(l.n, 7);
        assert_eq!(l.expand(), vec![10, 20, 20, 30, 30, 30, 30]);
        assert_eq!(l.offset(4), 30);
    }
}
