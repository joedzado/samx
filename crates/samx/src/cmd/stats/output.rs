//! `output_stats` and `gcd_percentile` from samtools 1.25 `stats.c`.

use std::io::Write;

use super::acc::{Acgtno, GcDepth, Info, NGC, NQUALS, Stats};
use super::cfmt;
use super::isize::{IN, OTHER, OUT};

/// The program identity samtools prints in its first line (the output format's version tag,
/// which plot-bamstats and MultiQC recognise).
pub const PRODUCED_BY: &str = "samtools stats (1.25+htslib-1.25)";

fn gcd_cmp(a: &GcDepth, b: &GcDepth) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    if a.gc < b.gc {
        return Less;
    }
    if a.gc > b.gc {
        return Greater;
    }
    a.depth.cmp(&b.depth)
}

/// `gcd_percentile` (float arithmetic as in C).
fn gcd_percentile(gcd: &[GcDepth], n: i32, p: i32) -> f32 {
    let nf = (p as f32) * ((n + 1) as f32) / 100.0;
    let k = nf as i32;
    if k <= 0 {
        return gcd[0].depth as f32;
    }
    if k >= n {
        return gcd[(n - 1) as usize].depth as f32;
    }
    let d = nf - k as f32;
    let lo = gcd[(k - 1) as usize].depth;
    let hi = gcd[k as usize].depth;
    lo as f32 + d * (hi.wrapping_sub(lo) as f32)
}

/// Fold `[cycle * 16 + code]` counts into samtools' per-cycle A/C/G/T/N/other.
fn fold(fwd: &[u64], rev: &[u64], cycle: usize) -> Acgtno {
    let mut a = Acgtno::default();
    for cnt in [fwd, rev] {
        let c = &cnt[cycle * 16..cycle * 16 + 16];
        a.a += c[1];
        a.c += c[2];
        a.g += c[4];
        a.t += c[8];
        a.n += c[15];
        a.other += c.iter().sum::<u64>() - c[1] - c[2] - c[4] - c[8] - c[15];
    }
    a
}

/// `acgtno_revcomp`: read-oriented A/C/G/T of first and last fragments.
fn revcomp(s: &Stats, cycle: usize) -> Acgtno {
    let mut a = Acgtno::default();
    for (k, cnt) in s.bases.iter().enumerate() {
        let c = &cnt[cycle * 16..cycle * 16 + 16];
        if k & 1 == 0 {
            a.a += c[1];
            a.c += c[2];
            a.g += c[4];
            a.t += c[8];
        } else {
            a.t += c[1];
            a.g += c[2];
            a.c += c[4];
            a.a += c[8];
        }
    }
    a
}

macro_rules! w {
    ($o:expr, $($a:tt)*) => { let _ = write!($o, $($a)*); };
}

fn pf(o: &mut Vec<u8>, v: f64, prec: usize) {
    o.extend_from_slice(cfmt::fs(v, prec).as_bytes());
}

/// `output_stats`
pub fn output_stats(o: &mut Vec<u8>, s: &mut Stats, info: &Info, sparse: bool) {
    let n_items = s.isize.nitems();
    let (mut nisize, mut nisize_inward, mut nisize_outward, mut nisize_other) =
        (0u64, 0u64, 0u64, 0u64);
    let half = |v: u64| ((v as f64) * 0.5) as u64;
    for isize in 0..n_items {
        for f in [IN, OUT, OTHER] {
            let v = s.isize.get(isize, f);
            s.isize.set(isize, f, half(v));
        }
        let (i, ou, ot) = (
            s.isize.get(isize, IN),
            s.isize.get(isize, OUT),
            s.isize.get(isize, OTHER),
        );
        nisize_inward = nisize_inward.wrapping_add(i);
        nisize_outward = nisize_outward.wrapping_add(ou);
        nisize_other = nisize_other.wrapping_add(ot);
        nisize = nisize.wrapping_add(i.wrapping_add(ou).wrapping_add(ot));
    }
    let tot = |s: &Stats, k: i32| {
        s.isize
            .get(k, IN)
            .wrapping_add(s.isize.get(k, OUT))
            .wrapping_add(s.isize.get(k, OTHER))
    };
    let nisize_zero = tot(s, 0);
    nisize = nisize.saturating_sub(nisize_zero);
    let mut ibulk: i32 = if nisize_zero > 0 { 1 } else { 0 };
    let (mut bulk, mut avg_isize, mut sd_isize) = (0f64, 0f64, 0f64);
    for isize in 1..n_items {
        let num = tot(s, isize);
        if num > 0 {
            ibulk = isize + 1;
        }
        bulk += num as f64;
        avg_isize += (isize as u64).wrapping_mul(num) as f64;
        if bulk / nisize as f64 > f64::from(info.isize_main_bulk) {
            ibulk = isize + 1;
            nisize = bulk as u64;
            break;
        }
    }
    avg_isize /= if nisize != 0 { nisize as f64 } else { 1.0 };
    for isize in 1..ibulk {
        sd_isize +=
            tot(s, isize) as f64 * (f64::from(isize) - avg_isize) * (f64::from(isize) - avg_isize)
                / if nisize != 0 { nisize as f64 } else { 1.0 };
    }
    sd_isize = sd_isize.sqrt();

    w!(
        o,
        "# This file was produced by {PRODUCED_BY} and can be plotted using plot-bamstats\n"
    );
    match &s.split_name {
        Some(name) => {
            w!(
                o,
                "# This file contains statistics only for reads with tag: {}=",
                info.split_tag.as_deref().unwrap_or("")
            );
            o.extend_from_slice(name);
            o.push(b'\n');
        }
        None => {
            w!(o, "# This file contains statistics for all reads.\n");
        }
    }
    w!(o, "# The command line was:  {}", info.argv[0]);
    for a in &info.argv[1..] {
        w!(o, " {a}");
    }
    w!(o, "\n");
    w!(
        o,
        "# CHK, Checksum\t[2]Read Names\t[3]Sequences\t[4]Qualities\n"
    );
    w!(
        o,
        "# CHK, CRC32 of reads which passed filtering followed by addition (32bit overflow)\n"
    );
    w!(
        o,
        "CHK\t{:08x}\t{:08x}\t{:08x}\n",
        s.checksum[0],
        s.checksum[1],
        s.checksum[2]
    );
    let l = |v: u64| v as i64;
    let nseq = s
        .nreads_1st
        .wrapping_add(s.nreads_2nd)
        .wrapping_add(s.nreads_other);
    w!(
        o,
        "# Summary Numbers. Use `grep ^SN | cut -f 2-` to extract this part.\n"
    );
    w!(
        o,
        "SN\traw total sequences:\t{}\t# excluding supplementary and secondary reads\n",
        l(s.nreads_filtered.wrapping_add(nseq))
    );
    w!(o, "SN\tfiltered sequences:\t{}\n", l(s.nreads_filtered));
    w!(o, "SN\tsequences:\t{}\n", l(nseq));
    w!(
        o,
        "SN\tis sorted:\t{}\t# {} by coordinate\n",
        u8::from(s.is_sorted),
        if s.is_sorted { "sorted" } else { "not sorted" }
    );
    w!(o, "SN\t1st fragments:\t{}\n", l(s.nreads_1st));
    w!(o, "SN\tlast fragments:\t{}\n", l(s.nreads_2nd));
    w!(
        o,
        "SN\treads mapped:\t{}\n",
        l(s.nreads_paired_and_mapped
            .wrapping_add(s.nreads_single_mapped))
    );
    w!(
        o,
        "SN\treads mapped and paired:\t{}\t# paired-end technology bit set + both mates mapped\n",
        l(s.nreads_paired_and_mapped)
    );
    w!(o, "SN\treads unmapped:\t{}\n", l(s.nreads_unmapped));
    w!(
        o,
        "SN\treads properly paired:\t{}\t# proper-pair bit set\n",
        l(s.nreads_properly_paired)
    );
    w!(
        o,
        "SN\treads paired:\t{}\t# paired-end technology bit set\n",
        l(s.nreads_paired_tech)
    );
    w!(
        o,
        "SN\treads duplicated:\t{}\t# PCR or optical duplicate bit set\n",
        l(s.nreads_dup)
    );
    w!(
        o,
        "SN\treads MQ0:\t{}\t# mapped and MQ=0\n",
        l(s.nreads_mq0)
    );
    w!(o, "SN\treads QC failed:\t{}\n", l(s.nreads_qcfailed));
    w!(
        o,
        "SN\tnon-primary alignments:\t{}\n",
        l(s.nreads_secondary)
    );
    w!(
        o,
        "SN\tsupplementary alignments:\t{}\n",
        l(s.nreads_supplementary)
    );
    w!(
        o,
        "SN\ttotal length:\t{}\t# ignores clipping\n",
        l(s.total_len)
    );
    w!(
        o,
        "SN\ttotal first fragment length:\t{}\t# ignores clipping\n",
        l(s.total_len_1st)
    );
    w!(
        o,
        "SN\ttotal last fragment length:\t{}\t# ignores clipping\n",
        l(s.total_len_2nd)
    );
    w!(
        o,
        "SN\tbases mapped:\t{}\t# ignores clipping\n",
        l(s.nbases_mapped)
    );
    w!(
        o,
        "SN\tbases mapped (cigar):\t{}\t# more accurate\n",
        l(s.nbases_mapped_cigar)
    );
    w!(o, "SN\tbases trimmed:\t{}\n", l(s.nbases_trimmed));
    w!(o, "SN\tbases duplicated:\t{}\n", l(s.total_len_dup));
    w!(
        o,
        "SN\tmismatches:\t{}\t# from NM fields\n",
        l(s.nmismatches)
    );
    let err_rate = if s.nbases_mapped_cigar != 0 {
        s.nmismatches as f32 / s.nbases_mapped_cigar as f32
    } else {
        0.0
    };
    let mut t = String::new();
    cfmt::e(&mut t, f64::from(err_rate));
    w!(
        o,
        "SN\terror rate:\t{t}\t# mismatches / bases mapped (cigar)\n"
    );
    let avg_read_length: f32 = if nseq != 0 {
        s.total_len as f32 / nseq as f32
    } else {
        0.0
    };
    w!(o, "SN\taverage length:\t");
    pf(o, f64::from(avg_read_length), 0);
    w!(o, "\nSN\taverage first fragment length:\t");
    pf(
        o,
        f64::from(if s.nreads_1st != 0 {
            s.total_len_1st as f32 / s.nreads_1st as f32
        } else {
            0.0
        }),
        0,
    );
    w!(o, "\nSN\taverage last fragment length:\t");
    pf(
        o,
        f64::from(if s.nreads_2nd != 0 {
            s.total_len_2nd as f32 / s.nreads_2nd as f32
        } else {
            0.0
        }),
        0,
    );
    w!(o, "\n");
    w!(o, "SN\tmaximum length:\t{}\n", s.max_len);
    w!(o, "SN\tmaximum first fragment length:\t{}\n", s.max_len_1st);
    w!(o, "SN\tmaximum last fragment length:\t{}\n", s.max_len_2nd);
    w!(o, "SN\taverage quality:\t");
    pf(
        o,
        if s.total_len != 0 {
            s.sum_qual as f64 / s.total_len as f64
        } else {
            0.0
        },
        1,
    );
    w!(o, "\nSN\tinsert size average:\t");
    pf(o, avg_isize, 1);
    w!(o, "\nSN\tinsert size standard deviation:\t");
    pf(o, sd_isize, 1);
    w!(o, "\n");
    w!(o, "SN\tinward oriented pairs:\t{}\n", l(nisize_inward));
    w!(o, "SN\toutward oriented pairs:\t{}\n", l(nisize_outward));
    w!(
        o,
        "SN\tpairs with other orientation:\t{}\n",
        l(nisize_other)
    );
    w!(
        o,
        "SN\tpairs on different chromosomes:\t{}\n",
        l(s.nreads_anomalous) / 2
    );
    w!(o, "SN\tpercentage of properly paired reads (%):\t");
    pf(
        o,
        f64::from(if nseq != 0 {
            (100u64.wrapping_mul(s.nreads_properly_paired)) as f32 / nseq as f32
        } else {
            0.0
        }),
        1,
    );
    w!(o, "\n");
    if s.target_count != 0 {
        w!(o, "SN\tbases inside the target:\t{}\n", s.target_count);
        let mut cov_sum = 0u64;
        let from = info.cov_threshold.wrapping_add(1).max(0);
        for icov in from..s.ncov {
            cov_sum = cov_sum.wrapping_add(s.cov[icov as usize]);
        }
        w!(
            o,
            "SN\tpercentage of target genome with coverage > {} (%):\t",
            info.cov_threshold
        );
        pf(
            o,
            f64::from(100u64.wrapping_mul(cov_sum) as f32 / s.target_count as f32),
            2,
        );
        w!(o, "\n");
    }

    if s.max_len < s.nbases {
        s.max_len += 1;
    }
    if s.max_qual + 1 < NQUALS as i32 && s.max_qual < 255 {
        s.max_qual += 1;
    }
    let nb = s.nbases as usize;
    for (w, tag, title) in [(0, "FFQ", "First"), (1, "LFQ", "Last")] {
        w!(
            o,
            "# {title} Fragment Qualities. Use `grep ^{tag} | cut -f 2-` to extract this part.\n"
        );
        w!(
            o,
            "# Columns correspond to qualities and rows to cycles. First column is the cycle number.\n"
        );
        let maxl = if w == 0 { s.max_len_1st } else { s.max_len_2nd };
        for ibase in 0..maxl.max(0) as usize {
            w!(o, "{tag}\t{}", ibase + 1);
            for iqual in 0..=s.max_qual as usize {
                w!(o, "\t{}", s.quals[w][iqual * nb + ibase] as i64);
            }
            w!(o, "\n");
        }
    }
    if let Some(mpc) = &s.mpc_buf {
        w!(
            o,
            "# Mismatches per cycle and quality. Use `grep ^MPC | cut -f 2-` to extract this part.\n"
        );
        w!(
            o,
            "# Columns correspond to qualities, rows to cycles. First column is the cycle number, second\n"
        );
        w!(
            o,
            "# is the number of N's and the rest is the number of mismatches\n"
        );
        for ibase in 0..s.max_len.max(0) as usize {
            w!(o, "MPC\t{}", ibase + 1);
            for iqual in 0..=s.max_qual as usize {
                w!(o, "\t{}", mpc[ibase * NQUALS + iqual] as i64);
            }
            w!(o, "\n");
        }
    }
    for (tag, title, gc) in [("GCF", "first", &s.gc_1st), ("GCL", "last", &s.gc_2nd)] {
        w!(
            o,
            "# GC Content of {title} fragments. Use `grep ^{tag} | cut -f 2-` to extract this part.\n"
        );
        let mut prev = 0usize;
        for ibase in 0..NGC {
            if gc[ibase] == gc[prev] {
                continue;
            }
            w!(o, "{tag}\t");
            pf(o, (ibase + prev) as f64 * 0.5 * 100.0 / (NGC - 1) as f64, 2);
            w!(o, "\t{}\n", gc[prev] as i64);
            prev = ibase;
        }
    }
    let max_len = s.max_len.max(0) as usize;
    let pct = |o: &mut Vec<u8>, v: u64, sum: u64| {
        o.push(b'\t');
        pf(o, 100.0 * v as f64 / sum as f64, 2);
    };
    w!(
        o,
        "# ACGT content per cycle. Use `grep ^GCC | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N and O counts as a percentage of all A/C/G/T bases [%]\n"
    );
    let first: Vec<Acgtno> = (0..max_len)
        .map(|c| fold(&s.bases[0], &s.bases[1], c))
        .collect();
    let last: Vec<Acgtno> = (0..max_len)
        .map(|c| fold(&s.bases[2], &s.bases[3], c))
        .collect();
    for ibase in 0..max_len {
        let (a1, a2) = (&first[ibase], &last[ibase]);
        let sum = a1.a + a1.c + a1.g + a1.t + a2.a + a2.c + a2.g + a2.t;
        if sum == 0 {
            continue;
        }
        w!(o, "GCC\t{}", ibase + 1);
        for v in [
            a1.a + a2.a,
            a1.c + a2.c,
            a1.g + a2.g,
            a1.t + a2.t,
            a1.n + a2.n,
            a1.other + a2.other,
        ] {
            pct(o, v, sum);
        }
        w!(o, "\n");
    }
    w!(
        o,
        "# ACGT content per cycle, read oriented. Use `grep ^GCT | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]\n"
    );
    for ibase in 0..max_len {
        let a = revcomp(s, ibase);
        let sum = a.a + a.c + a.g + a.t;
        if sum == 0 {
            continue;
        }
        w!(o, "GCT\t{}", ibase + 1);
        for v in [a.a, a.c, a.g, a.t] {
            pct(o, v, sum);
        }
        w!(o, "\n");
    }
    for (tag, ttag, title, rows) in [
        ("FBC", "FTC", "first", &first),
        ("LBC", "LTC", "last", &last),
    ] {
        w!(
            o,
            "# ACGT content per cycle for {title} fragments. Use `grep ^{tag} | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N and O counts as a percentage of all A/C/G/T bases [%]\n"
        );
        let (mut ta, mut tc, mut tg, mut tt, mut tn) = (0u64, 0u64, 0u64, 0u64, 0u64);
        for (ibase, a) in rows.iter().enumerate() {
            let sum = a.a + a.c + a.g + a.t;
            ta += a.a;
            tc += a.c;
            tg += a.g;
            tt += a.t;
            tn += a.n;
            if sum != 0 {
                w!(o, "{tag}\t{}", ibase + 1);
                for v in [a.a, a.c, a.g, a.t, a.n, a.other] {
                    pct(o, v, sum);
                }
                w!(o, "\n");
            }
        }
        w!(
            o,
            "# ACGT raw counters for {title} fragments. Use `grep ^{ttag} | cut -f 2-` to extract this part. The columns are: A,C,G,T,N base counters\n"
        );
        w!(
            o,
            "{ttag}\t{}\t{}\t{}\t{}\t{}\n",
            ta as i64,
            tc as i64,
            tg as i64,
            tt as i64,
            tn as i64
        );
    }

    for b in &s.barcodes {
        if b.nbases == 0 {
            continue;
        }
        let tn = String::from_utf8_lossy(&b.tag_name);
        let qn = String::from_utf8_lossy(&b.qual_name);
        w!(
            o,
            "# ACGT content per cycle for barcodes. Use `grep ^{tn}C | cut -f 2-` to extract this part. The columns are: cycle; A,C,G,T base counts as a percentage of all A/C/G/T bases [%]; and N counts as a percentage of all A/C/G/T bases [%]\n"
        );
        let part = |ibase: i32| -> (i32, i32) {
            if b.tag_sep < 0 || ibase < b.tag_sep {
                (1, ibase + 1)
            } else {
                (2, ibase - b.tag_sep)
            }
        };
        for ibase in 0..b.nbases as i32 {
            if ibase == b.tag_sep {
                continue;
            }
            let a = &b.acgtno[ibase as usize];
            let sum = a.a + a.c + a.g + a.t;
            if sum != 0 {
                let (p, c) = part(ibase);
                w!(o, "{tn}C{p}\t{c}");
                for v in [a.a, a.c, a.g, a.t, a.n] {
                    pct(o, v, sum);
                }
                w!(o, "\n");
            }
        }
        w!(
            o,
            "# Barcode Qualities. Use `grep ^{qn}Q | cut -f 2-` to extract this part.\n"
        );
        w!(
            o,
            "# Columns correspond to qualities and rows to barcode cycles. First column is the cycle number.\n"
        );
        for ibase in 0..b.nbases as i32 {
            if ibase == b.tag_sep {
                continue;
            }
            let (p, c) = part(ibase);
            w!(o, "{qn}Q{p}\t{c}");
            for iqual in 0..=b.max_qual {
                if iqual < 0 {
                    break;
                }
                w!(
                    o,
                    "\t{}",
                    b.quals[ibase as usize * NQUALS + iqual as usize] as i64
                );
            }
            w!(o, "\n");
        }
    }

    w!(
        o,
        "# Insert sizes. Use `grep ^IS | cut -f 2-` to extract this part. The columns are: insert size, pairs total, inward oriented pairs, outward oriented pairs, other pairs\n"
    );
    for isize in 0..ibulk {
        let i = s.isize.get(isize, IN) as i64;
        let ou = s.isize.get(isize, OUT) as i64;
        let ot = s.isize.get(isize, OTHER) as i64;
        let total = i.wrapping_add(ou).wrapping_add(ot);
        if !sparse || total > 0 {
            w!(o, "IS\t{isize}\t{total}\t{i}\t{ou}\t{ot}\n");
        }
    }
    for (tag, title, maxl, v) in [
        ("RL", "Read lengths.", s.max_len, &s.read_lengths),
        (
            "FRL",
            "Read lengths - first fragments.",
            s.max_len_1st,
            &s.read_lengths_1st,
        ),
        (
            "LRL",
            "Read lengths - last fragments.",
            s.max_len_2nd,
            &s.read_lengths_2nd,
        ),
    ] {
        w!(
            o,
            "# {title} Use `grep ^{tag} | cut -f 2-` to extract this part. The columns are: read length, count\n"
        );
        for ilen in 0..maxl.max(0) as usize {
            let c = v.get(ilen + 1).copied().unwrap_or(0);
            if c > 0 {
                w!(o, "{tag}\t{}\t{}\n", ilen + 1, c as i64);
            }
        }
    }
    w!(
        o,
        "# Mapping qualities for reads !(UNMAP|SECOND|SUPPL|QCFAIL|DUP). Use `grep ^MAPQ | cut -f 2-` to extract this part. The columns are: mapq, count\n"
    );
    for (q, &c) in s.mapping_qualities.iter().enumerate() {
        if c > 0 {
            w!(o, "MAPQ\t{q}\t{}\n", c as i64);
        }
    }
    w!(
        o,
        "# Indel distribution. Use `grep ^ID | cut -f 2-` to extract this part. The columns are: length, number of insertions, number of deletions\n"
    );
    for ilen in 0..s.nindels as usize {
        if s.insertions[ilen] > 0 || s.deletions[ilen] > 0 {
            w!(
                o,
                "ID\t{}\t{}\t{}\n",
                ilen + 1,
                s.insertions[ilen] as i64,
                s.deletions[ilen] as i64
            );
        }
    }
    w!(
        o,
        "# Indels per cycle. Use `grep ^IC | cut -f 2-` to extract this part. The columns are: cycle, number of insertions (fwd), .. (rev) , number of deletions (fwd), .. (rev)\n"
    );
    for ilen in 0..=nb {
        let v = [
            s.ins_cycles_1st[ilen],
            s.ins_cycles_2nd[ilen],
            s.del_cycles_1st[ilen],
            s.del_cycles_2nd[ilen],
        ];
        if v.iter().any(|&x| x > 0) {
            w!(
                o,
                "IC\t{}\t{}\t{}\t{}\t{}\n",
                ilen + 1,
                v[0] as i64,
                v[1] as i64,
                v[2] as i64,
                v[3] as i64
            );
        }
    }

    if s.is_sorted {
        w!(
            o,
            "# Coverage distribution. Use `grep ^COV | cut -f 2-` to extract this part.\n"
        );
        let (cmin, cstep) = (info.cov_min, info.cov_step);
        let ncov = s.ncov as usize;
        if s.cov[0] != 0 {
            w!(
                o,
                "COV\t[<{}]\t{}\t{}\n",
                cmin,
                cmin.wrapping_sub(1),
                s.cov[0] as i64
            );
        }
        for (icov, &c) in s
            .cov
            .iter()
            .enumerate()
            .take(ncov.saturating_sub(1))
            .skip(1)
        {
            if c != 0 {
                let i = icov as i32;
                let lo = cmin.wrapping_add((i - 1).wrapping_mul(cstep));
                let hi = cmin.wrapping_add(i.wrapping_mul(cstep)).wrapping_sub(1);
                w!(o, "COV\t[{lo}-{hi}]\t{hi}\t{}\n", c as i64);
            }
        }
        if s.cov[ncov - 1] != 0 {
            let v = cmin
                .wrapping_add((s.ncov - 2).wrapping_mul(cstep))
                .wrapping_sub(1);
            w!(o, "COV\t[{v}<]\t{v}\t{}\n", s.cov[ncov - 1] as i64);
        }

        w!(
            o,
            "# GC-depth. Use `grep ^GCD | cut -f 2-` to extract this part. The columns are: GC%, unique sequence percentiles, 10th, 25th, 50th, 75th and 90th depth percentile\n"
        );
        let igcd_n = s.igcd as usize;
        for g in s.gcd.iter_mut().take(igcd_n) {
            if info.has_fai {
                g.gc = (100.0 * f64::from(g.gc)).round_ties_even() as f32;
            } else if g.depth != 0 {
                g.gc = (100.0 * f64::from(g.gc) / f64::from(g.depth)).round_ties_even() as f32;
            }
        }
        if s.ngcd() != 0 {
            s.gcd[..=igcd_n].sort_by(gcd_cmp);
        }
        let mut igcd = 0usize;
        let bin = info.gcd_bin_size as f32;
        while igcd < igcd_n {
            let mut nbins = 0usize;
            let mut itmp = igcd;
            let gc = s.gcd[igcd].gc;
            while itmp < igcd_n && (s.gcd[itmp].gc - gc).abs() < 0.1 {
                nbins += 1;
                itmp += 1;
            }
            let g = &s.gcd[igcd..];
            let nb = nbins as i32;
            w!(o, "GCD\t");
            pf(o, f64::from(gc), 1);
            o.push(b'\t');
            pf(
                o,
                (igcd + nbins + 1) as f64 * 100.0 / (igcd_n + 1) as f64,
                3,
            );
            for p in [10, 25, 50, 75, 90] {
                o.push(b'\t');
                pf(
                    o,
                    f64::from(gcd_percentile(g, nb, p) * avg_read_length / bin),
                    3,
                );
            }
            o.push(b'\n');
            igcd += nbins;
        }
    }

    if let Some(rs) = &s.rstat {
        w!(
            o,
            "# Reference statistics. Use `grep ^RFS | cut -f 2-` to extract this part.\n"
        );
        w!(
            o,
            "# Total count, Output count, Average GC, Min length, Max length, Average length, Total length in first row.\n"
        );
        w!(
            o,
            "# Sequence name, Length, GC content, Unknown count in following rows.\n"
        );
        w!(o, "RFS\t{}\t{}\t", rs.refseq_total_count, rs.refseq_count);
        pf(o, f64::from(rs.avggc), 2);
        w!(o, "\t{}\t{}\t", rs.minlen, rs.maxlen);
        pf(o, f64::from(rs.avglen), 2);
        w!(o, "\t{}\n", rs.combinedlen);
        for (i, name) in rs.refseq_name.iter().enumerate() {
            let Some(name) = name else { continue };
            o.extend_from_slice(b"RFS\t");
            o.extend_from_slice(name);
            w!(o, "\t{}\t", rs.reflen[i]);
            pf(o, f64::from(rs.refgc[i]), 2);
            w!(o, "\t{}\n", rs.ref_n[i]);
        }
    }
}
