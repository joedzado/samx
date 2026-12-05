//! `collate -f`: the ring of `-r` waiting reads (`bam_list_t`) and the read-name hash
//! (`khash bam_store`) of `bamshuf`. A pair is written as soon as its second read arrives (READ1
//! first); a read pushed out of the ring, and every read still waiting at the end (in ring slot
//! order), goes to the temporary files like any record of the normal mode.

use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, ReadError};

use super::bins::Bins;
use super::out::Out;
use crate::cmd::rawbam::{BAM_FREAD1, BAM_FREAD2, BAM_FSECONDARY, BAM_FSUPPLEMENTARY, Records};

#[derive(Default)]
struct Slot {
    rec: Vec<u8>,
    /// `bam_item_t::written`: the slot is free.
    written: bool,
}

const EMPTY: u32 = u32::MAX;

/// Read names of the waiting reads → ring slot (open addressing, linear probing).
struct NameTable {
    entries: Vec<(u64, u32)>,
    len: usize,
}

fn name_hash(name: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in name {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h ^ (h >> 29)
}

impl NameTable {
    fn new() -> Self {
        Self {
            entries: vec![(0, EMPTY); 16],
            len: 0,
        }
    }

    fn mask(&self) -> usize {
        self.entries.len() - 1
    }

    fn find(&self, h: u64, name: &[u8], slots: &[Slot]) -> Option<usize> {
        let mask = self.mask();
        let mut i = h as usize & mask;
        loop {
            let (eh, s) = self.entries[i];
            if s == EMPTY {
                return None;
            }
            if eh == h && slots[s as usize].rec.qname() == name {
                return Some(i);
            }
            i = (i + 1) & mask;
        }
    }

    fn insert(&mut self, h: u64, slot: u32) {
        if (self.len + 1) * 2 > self.entries.len() {
            let cap = self.entries.len() * 2;
            let old = std::mem::replace(&mut self.entries, vec![(0, EMPTY); cap]);
            for (eh, s) in old {
                if s != EMPTY {
                    self.place(eh, s);
                }
            }
        }
        self.place(h, slot);
        self.len += 1;
    }

    fn place(&mut self, h: u64, slot: u32) {
        let mask = self.mask();
        let mut i = h as usize & mask;
        while self.entries[i].1 != EMPTY {
            i = (i + 1) & mask;
        }
        self.entries[i] = (h, slot);
    }

    /// Remove entry `at` (backward-shift deletion).
    fn remove_at(&mut self, at: usize) {
        let mask = self.mask();
        let mut i = at;
        let mut j = at;
        loop {
            j = (j + 1) & mask;
            if self.entries[j].1 == EMPTY {
                break;
            }
            let k = self.entries[j].0 as usize & mask;
            let stays = if i <= j {
                i < k && k <= j
            } else {
                i < k || k <= j
            };
            if !stays {
                self.entries[i] = self.entries[j];
                i = j;
            }
        }
        self.entries[i] = (0, EMPTY);
        self.len -= 1;
    }
}

/// Why fast mode stopped.
pub enum FastFail {
    /// samtools' `goto fast_fail` (no final flush).
    Stop(Vec<String>),
    /// The input could not be read (after the final flush).
    Read(String),
}

/// The fast-mode loop of `bamshuf`. Pairs go to `out`; other primary READ1/READ2 reads to `bins`.
pub fn collate_fast(
    input: &mut impl Records,
    header: &Header,
    out: &mut Out<'_>,
    bins: &mut Bins<'_>,
    store_max: i32,
) -> Result<(), FastFail> {
    let size = store_max.max(2) as usize;
    let mut slots: Vec<Slot> = Vec::new();
    let mut index = 0usize;
    let mut table = NameTable::new();
    let stop = |m: &str| FastFail::Stop(vec![m.to_string()]);

    let read = input.each(header, |rec| -> Result<(), FastFail> {
        let flag = rec.flag();
        let readflag = flag & (BAM_FREAD1 | BAM_FREAD2);
        // strictly paired reads only
        if flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) != 0
            || !(readflag == BAM_FREAD1 || readflag == BAM_FREAD2)
        {
            return Ok(());
        }
        let h = name_hash(rec.qname());
        if let Some(at) = table.find(h, rec.qname(), &slots) {
            // A match: write out the reads in R1 R2 order.
            let s = table.entries[at].1 as usize;
            let stored = &slots[s].rec;
            let (r1, r2): (&[u8], &[u8]) = if flag & BAM_FREAD1 != 0 {
                (&rec[..], &stored[..])
            } else {
                (&stored[..], &rec[..])
            };
            out.write_record(header, r1)
                .map_err(|_| stop("[collate] ERROR: could not write r1 alignment."))?;
            out.write_record(header, r2)
                .map_err(|_| stop("[collate] ERROR: could not write r2 alignment."))?;
            slots[s].written = true;
            table.remove_at(at);
            return Ok(());
        }
        // A new read: store it, and push out the read in the next slot if it is still waiting.
        if index == slots.len() {
            slots.push(Slot {
                rec: Vec::new(),
                written: true,
            });
        }
        std::mem::swap(&mut slots[index].rec, rec);
        slots[index].written = false;
        table.insert(h, index as u32);
        index += 1;
        if index >= size {
            index = 0;
        }
        if index < slots.len() && !slots[index].written {
            // samtools ignores a failure here (it tests `write_to_bin_file(…) < 0`).
            if let Err(m) = bins.push(&slots[index].rec) {
                eprintln!("{m}");
            }
            slots[index].written = true;
            let name = slots[index].rec.qname();
            match table.find(name_hash(name), name, &slots) {
                Some(at) => table.remove_at(at),
                None => return Err(stop("[collate] ERROR: stored value not in hash.")),
            }
        }
        Ok(())
    });
    let read_err = match read {
        Ok(()) => None,
        Err(Ok(f)) => return Err(f),
        Err(Err(ReadError(m))) => Some(m),
    };
    // The reads still waiting, in slot order.
    for slot in &slots {
        if !slot.written {
            bins.push(&slot.rec).map_err(|m| FastFail::Stop(vec![m]))?;
        }
    }
    match read_err {
        Some(m) => Err(FastFail::Read(m)),
        None => Ok(()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(name: &[u8]) -> Slot {
        let mut r = vec![0u8; 32];
        r[8] = (name.len() + 1) as u8;
        r.extend_from_slice(name);
        r.push(0);
        Slot {
            rec: r,
            written: false,
        }
    }

    #[test]
    fn table_insert_find_remove() {
        let slots: Vec<Slot> = (0..500).map(|i| rec(format!("r{i}").as_bytes())).collect();
        let mut t = NameTable::new();
        for (i, s) in slots.iter().enumerate() {
            let n = s.rec.qname();
            assert!(t.find(name_hash(n), n, &slots).is_none());
            t.insert(name_hash(n), i as u32);
        }
        for (i, s) in slots.iter().enumerate().filter(|(i, _)| i % 3 == 0) {
            let n = s.rec.qname();
            let at = t.find(name_hash(n), n, &slots).expect("present");
            assert_eq!(t.entries[at].1 as usize, i);
            t.remove_at(at);
        }
        for (i, s) in slots.iter().enumerate() {
            let n = s.rec.qname();
            assert_eq!(t.find(name_hash(n), n, &slots).is_some(), i % 3 != 0);
        }
        assert_eq!(t.len, 500 - 167);
    }
}
