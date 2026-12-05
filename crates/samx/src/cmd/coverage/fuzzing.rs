//! `samx coverage` on arbitrary BAM bytes, for the fuzz crate (same layout and bounds as
//! `depth::fuzzing`): the pileup engine, the read filters, the table and both histogram styles.
//! Must never panic, and the fast pileup engine must print exactly what the line-by-line port of
//! htslib's pileup (`pileup_ref`) prints.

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
    let Some(mut fast_inputs) = inputs(&z, nfiles, need) else {
        return;
    };
    let Some(mut ref_inputs) = inputs(&z, nfiles, need) else {
        return;
    };
    let histogram = bit(o1, 1);
    let mut p = Params {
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
        reference_pileup: false,
    };
    let mut fast = Vec::new();
    let fast_status = coverage(&mut fast_inputs, &mut fast, &p);
    p.reference_pileup = true;
    let mut reference = Vec::new();
    let ref_status = coverage(&mut ref_inputs, &mut reference, &p);
    assert_eq!(
        fast_status, ref_status,
        "exit status differs from the reference pileup"
    );
    assert!(
        fast == reference,
        "output differs from the reference pileup:\n{}\n---\n{}",
        String::from_utf8_lossy(&fast),
        String::from_utf8_lossy(&reference)
    );
}
