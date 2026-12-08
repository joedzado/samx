//! The checksum accumulators (`sums_t`) and the report (`sums_report`, `checksum_report`,
//! `checksum_bamseqchksum`).

use std::io::Write;

use super::crc::crc32;
use super::{Opts, Version};

/// `PRIME`
const PRIME: u32 = (1u32 << 31) - 1;

/// `update_hash`: multiplicative in the field modulo `PRIME`, zero avoided.
#[inline]
pub fn update_hash(hash: u64, crc: u32) -> u64 {
    let mut crc = crc & PRIME;
    if crc == 0 || crc == PRIME {
        crc = 1;
    }
    mod_prime(hash * u64::from(crc))
}

/// `x % PRIME` for `x < 2^62` (PRIME is the Mersenne prime 2^31 - 1: fold the high bits down).
#[inline]
fn mod_prime(x: u64) -> u64 {
    let p = u64::from(PRIME);
    let x = (x & p) + (x >> 31);
    let x = (x & p) + (x >> 31);
    if x >= p { x - p } else { x }
}

/// `sums_t`: row 0 is all reads, 1 QC pass, 2 QC fail.
#[derive(Clone)]
pub struct Sums {
    pub seq: [u64; 3],
    pub name: [u64; 3],
    pub qual: [u64; 3],
    pub aux: [u64; 3],
    pub pos: [u64; 3],
    pub cigar: [u64; 3],
    pub mate: [u64; 3],
    pub count: [u64; 3],
}

impl Default for Sums {
    /// `sums_init`: 1 everywhere (the hash multiplies, zero is banned), counts 0.
    fn default() -> Self {
        Self {
            seq: [1; 3],
            name: [1; 3],
            qual: [1; 3],
            aux: [1; 3],
            pos: [1; 3],
            cigar: [1; 3],
            mate: [1; 3],
            count: [0; 3],
        }
    }
}

/// `crcs_t`
#[derive(Clone, Copy)]
pub struct Crcs {
    pub seq: u32,
    pub name: u32,
    pub qual: u32,
    pub aux: u32,
    pub pos: u32,
    pub cigar: u32,
    pub mate: u32,
}

impl Crcs {
    pub const ONES: Crcs = Crcs {
        seq: 1,
        name: 1,
        qual: 1,
        aux: 1,
        pos: 1,
        cigar: 1,
        mate: 1,
    };
}

impl Sums {
    /// `sums_update_row`
    #[inline]
    pub fn update_row(&mut self, row: usize, c: &Crcs, count_crc: u32, n: u64) {
        self.seq[row] = update_hash(self.seq[row], count_crc ^ c.seq);
        self.name[row] = update_hash(self.name[row], count_crc ^ c.name);
        self.qual[row] = update_hash(self.qual[row], count_crc ^ c.qual);
        self.aux[row] = update_hash(self.aux[row], count_crc ^ c.aux);
        self.pos[row] = update_hash(self.pos[row], count_crc ^ c.pos);
        self.cigar[row] = update_hash(self.cigar[row], count_crc ^ c.cigar);
        self.mate[row] = update_hash(self.mate[row], count_crc ^ c.mate);
        self.count[row] = self.count[row].wrapping_add(n);
    }

    /// `sums_update`: one read into this group's rows. `count` is the read's index in order
    /// mode 1; every other order mode uses this group's own count.
    #[inline]
    pub fn update(&mut self, qcfail: bool, c: &Crcs, o: &Opts, count: u64) {
        let mut count_crc = 0;
        if o.in_order != 0 {
            let v = if o.in_order == 1 {
                count
            } else {
                self.count[0]
            };
            count_crc = crc32(0, &v.to_le_bytes());
        }
        self.update_row(0, c, count_crc, 1);
        if o.show_pass && !qcfail {
            self.update_row(1, c, count_crc, 1);
        }
        if o.show_fail && qcfail {
            self.update_row(2, c, count_crc, 1);
        }
    }
}

fn pad_right(out: &mut Vec<u8>, s: &[u8], width: usize) {
    out.extend_from_slice(s);
    for _ in s.len()..width {
        out.push(b' ');
    }
}

/// `sums_report`: one group, its all / pass / fail rows.
pub fn sums_report(out: &mut Vec<u8>, o: &Opts, h: &Sums, set: &[u8]) {
    const PASS: [&[u8]; 3] = [b"all", b"pass", b"fail"];
    for r in 0..3 {
        if r == 1 && !o.show_pass {
            continue;
        }
        if r == 2 && !o.show_fail {
            continue;
        }
        if o.verbose == 0 && h.count[r] == 0 {
            continue;
        }
        if o.tabs {
            out.extend_from_slice(set);
            out.push(b'\t');
            out.extend_from_slice(PASS[r]);
            let _ = write!(out, "\t{}\t", h.count[r]);
            if o.compat {
                out.push(b'\t');
            }
            let _ = write!(
                out,
                "{:x}\t{:x}\t{:x}\t{:x}",
                h.seq[r], h.name[r], h.qual[r], h.aux[r]
            );
            if o.check_pos {
                let _ = write!(out, "\t{:x}", h.pos[r]);
            }
            if o.check_cigar {
                let _ = write!(out, "\t{:x}", h.cigar[r]);
            }
            if o.check_mate {
                let _ = write!(out, "\t{:x}", h.mate[r]);
            }
        } else {
            pad_right(out, set, 10);
            out.push(b' ');
            pad_right(out, PASS[r], 4);
            let _ = write!(
                out,
                " {:12}  {:08x}  {:08x}  {:08x}  {:08x}",
                h.count[r], h.seq[r], h.name[r], h.qual[r], h.aux[r]
            );
            if o.check_pos {
                let _ = write!(out, "  {:08x}", h.pos[r]);
            }
            if o.check_cigar {
                let _ = write!(out, "  {:08x}", h.cigar[r]);
            }
            if o.check_mate {
                let _ = write!(out, "  {:08x}", h.mate[r]);
            }
        }

        // Merge all. update_hash takes a uint32_t, so the 64-bit values are truncated.
        let mut hc = 1u64;
        hc = update_hash(hc, (h.count[r] >> 32) as u32);
        hc = update_hash(hc, (h.count[r] & 0xffff_ffff) as u32);
        hc = update_hash(hc, h.seq[r] as u32);
        hc = update_hash(hc, h.name[r] as u32);
        hc = update_hash(hc, h.seq[r] as u32);
        hc = update_hash(hc, h.aux[r] as u32);
        if o.check_pos {
            hc = update_hash(hc, h.pos[r] as u32);
        }
        if o.check_cigar {
            hc = update_hash(hc, h.cigar[r] as u32);
        }
        if o.check_mate {
            hc = update_hash(hc, h.mate[r] as u32);
        }

        if o.show_combine {
            if o.tabs {
                let _ = writeln!(out, "\t{hc:x}");
            } else {
                let _ = writeln!(out, "  {hc:08x}");
            }
        } else {
            out.push(b'\n');
        }
    }
}

/// `bam_flag2str`
pub fn flag2str(flag: i32) -> Vec<u8> {
    const NAMES: [(i32, &str); 12] = [
        (1, "PAIRED"),
        (2, "PROPER_PAIR"),
        (4, "UNMAP"),
        (8, "MUNMAP"),
        (16, "REVERSE"),
        (32, "MREVERSE"),
        (64, "READ1"),
        (128, "READ2"),
        (256, "SECONDARY"),
        (512, "QCFAIL"),
        (1024, "DUP"),
        (2048, "SUPPLEMENTARY"),
    ];
    let mut s = Vec::new();
    for (bit, name) in NAMES {
        if flag & bit != 0 {
            if !s.is_empty() {
                s.push(b',');
            }
            s.extend_from_slice(name.as_bytes());
        }
    }
    s
}

/// The groups of a report in `strcmp` order.
fn sorted_groups(groups: &[(Vec<u8>, Sums)]) -> Vec<&(Vec<u8>, Sums)> {
    let mut v: Vec<&(Vec<u8>, Sums)> = groups.iter().collect();
    v.sort_by(|a, b| a.0.cmp(&b.0));
    v
}

/// `checksum_bamseqchksum`
fn bamseqchksum(
    out: &mut Vec<u8>,
    o: &mut Opts,
    all: &Sums,
    no_rg: &Sums,
    groups: &[(Vec<u8>, Sums)],
) {
    out.extend_from_slice(
        b"###\tset\tcount\t\tb_seq\tname_b_seq\tb_seq_qual\tb_seq_tags(BC,FI,QT,RT,TC)\n",
    );
    o.tabs = true;
    o.show_pass = true;
    o.verbose = 1;
    o.show_combine = false;
    sums_report(out, o, all, b"all");
    sums_report(out, o, no_rg, b"");
    for (name, s) in sorted_groups(groups) {
        sums_report(out, o, s, name);
    }
}

/// `checksum_report`: the report of one input (`fn_` is its name) as bytes to write. `None` is
/// htslib's failure to name the flags (cannot happen here).
pub fn checksum_report(
    fn_: &[u8],
    o: &mut Opts,
    ver: Version,
    all: &Sums,
    no_rg: &Sums,
    groups: &[(Vec<u8>, Sums)],
) -> Vec<u8> {
    let mut out = Vec::new();
    if o.compat {
        bamseqchksum(&mut out, o, all, no_rg, groups);
        return out;
    }
    let _ = write!(
        out,
        "# Checksum {}.{} for file:{}",
        ver.major,
        ver.minor,
        if o.tabs { "\t" } else { " " }
    );
    out.extend_from_slice(fn_);
    out.extend_from_slice(b"\n# Aux tags:");
    out.extend_from_slice(if o.tabs { b"\t" } else { b"          " });
    // `%s` of a NULL (a merge of files without an "Aux tags" line) prints "(null)"
    out.extend_from_slice(o.tag_str.as_deref().unwrap_or(b"(null)"));
    out.extend_from_slice(b"\n# BAM flags:");
    out.extend_from_slice(if o.tabs { b"\t" } else { b"         " });
    out.extend_from_slice(&flag2str(o.flag_mask));
    out.push(b'\n');
    if o.tabs {
        out.extend_from_slice(b"\n# Group\tQC\tcount\tflag+seq\t+name\t+qual\t+aux");
    } else {
        out.extend_from_slice(
            b"\n# Group    QC          count  flag+seq  +name     +qual     +aux    ",
        );
    }
    if o.check_pos {
        out.extend_from_slice(if o.tabs { b"\t+chr/pos" } else { b"  +chr/pos" });
    }
    if o.check_cigar {
        out.extend_from_slice(if o.tabs { b"\t+cigar" } else { b"  +cigar  " });
    }
    if o.check_mate {
        out.extend_from_slice(if o.tabs { b"\t+mate" } else { b"  +mate   " });
    }
    out.extend_from_slice(if o.tabs {
        b"\tcombined\n"
    } else {
        b"  combined\n"
    });

    sums_report(&mut out, o, all, b"all");
    if o.verbose != 0 || no_rg.count[0].wrapping_add(no_rg.count[1]) != 0 {
        sums_report(&mut out, o, no_rg, b"-");
    }
    for (name, s) in sorted_groups(groups) {
        sums_report(&mut out, o, s, name);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hash_rules() {
        assert_eq!(update_hash(1, 0), 1);
        assert_eq!(update_hash(1, PRIME), 1);
        assert_eq!(update_hash(1, 0x8000_0005), 5);
        assert_eq!(update_hash(3, 5), 15);
        assert_eq!(update_hash(PRIME as u64 - 1, 2), (PRIME as u64 - 2));
    }

    #[test]
    fn flags() {
        assert_eq!(flag2str(0), b"");
        assert_eq!(flag2str(0xc1), b"PAIRED,READ1,READ2");
        assert_eq!(
            flag2str(-1),
            b"PAIRED,PROPER_PAIR,UNMAP,MUNMAP,REVERSE,MREVERSE,READ1,READ2,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"
        );
    }
}

#[cfg(test)]
mod prime_tests {
    use super::*;

    #[test]
    fn mod_prime_matches_remainder() {
        let p = u64::from(PRIME);
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        for v in [
            0,
            1,
            p - 1,
            p,
            p + 1,
            2 * p,
            p * p,
            p * (p - 1),
            (1 << 62) - 1,
        ] {
            assert_eq!(mod_prime(v), v % p, "{v}");
        }
        for _ in 0..100_000 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            let h = (x >> 33) % p;
            let c = x & p;
            assert_eq!(mod_prime(h * c), (h * c) % p);
        }
    }
}
