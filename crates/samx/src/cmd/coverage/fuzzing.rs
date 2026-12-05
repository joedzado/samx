//! `samx coverage` on arbitrary BAM bytes, for the fuzz crate (same layout and bounds as
//! `depth::fuzzing`): the pileup port, the read filters, the table and both histogram styles.
//! Must never panic.

use std::io;

use super::{Filter, Params, coverage};
use crate::cmd::depth::fuzzing::{inputs, prepare};
use crate::cmd::depth::input::Need;

pub fn fuzz_coverage(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = prepare(data) else {
        return;
    };
    let bit = |o: u8, b: u8| o & b != 0;
    let need = Need {
        qual: true,
        qname: false,
    };
    let nfiles = if bit(o1, 8) { 2 } else { 1 };
    let Some(mut inputs) = inputs(&z, nfiles, need) else {
        return;
    };
    let histogram = bit(o1, 1);
    let p = Params {
        reg: None,
        filter: Filter {
            min_mapq: if bit(o0, 16) { i32::from(o2) } else { 0 },
            min_len: if bit(o0, 32) { i32::from(o2) } else { 0 },
            fail_flags: if bit(o0, 2) { 0x704 } else { 0 },
            required_flags: if bit(o0, 4) { 0x40 } else { 0 },
        },
        max_depth: match o1 >> 6 {
            0 => 1_000_000,
            1 => 0,
            2 => -1,
            _ => i32::from(o2 & 7),
        },
        min_baseq: if bit(o0, 8) { i32::from(o2 & 0x3f) } else { 0 },
        mindepth: i32::from((o1 >> 4) & 3),
        opt_n_bins: 1 + i32::from(o2 % 60),
        print_header: bit(o0, 1),
        print_tabular: !histogram,
        print_histogram: histogram,
        plot_coverage: bit(o1, 2),
        full_utf: !bit(o1, 4),
    };
    let _ = coverage(&mut inputs, io::sink(), &p);
}
