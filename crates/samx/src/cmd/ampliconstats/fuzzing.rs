//! Entry point for the `ampliconstats_records` fuzz target (not a public API). Must never panic.

use super::stats::{self, Args, Dump, Lookup, Ref, Stats};
use crate::cmd::ampliconclip::bed;
use crate::cmd::ampliconclip::fuzzing::records;
use samx_core::sort::record::RawRecord;

/// Reference names and lengths of the fuzz header.
const REFS: &[(&[u8], i64)] = &[(b"a", 1000), (b"b", 3000), (b"c", 5)];

/// `<max-delta><max-amp><max-amp-len><tcoord-min><tcoord-bin><bits>\n<BED>\0<records>`:
/// option bytes, a primer BED, then `<len u32><BAM record body>...` run through two "files".
pub fn fuzz_records(data: &[u8]) {
    let Some(nl) = data.iter().position(|&b| b == b'\n') else {
        return;
    };
    let (opts, rest) = (&data[..nl], &data[nl + 1..]);
    let o = |i: usize| i32::from(opts.get(i).copied().unwrap_or(0));
    let mut args = Args {
        max_delta: o(0) - 64,
        max_amp: o(1) * 4 - 8,
        max_amp_len: o(2) * 8 - 16,
        tcoord_min_count: o(3) - 8,
        tcoord_bin: (o(4) % 50).max(1),
        ..Args::default()
    };
    let bits = o(5);
    args.multi_ref = bits & 1 == 0;
    if bits & 2 != 0 {
        args.flag_filter = 0;
    }
    if bits & 4 != 0 {
        args.depth_bin = 0.5;
    }
    args.min_depth = [1 + (bits >> 3) % 4, 3, 0, 0, 0];
    let Some(z) = rest.iter().position(|&b| b == 0) else {
        return;
    };
    let Ok(bed) = bed::parse(&rest[..z], true, false) else {
        return;
    };
    let recs = records(&rest[z + 1..], REFS.len() as i32);

    let mut out = Vec::new();
    let mut refs: Vec<Ref> = REFS.iter().map(|_| Ref::default()).collect();
    for (i, (name, len)) in REFS.iter().enumerate() {
        let Some(bi) = bed.find(name) else { continue };
        let r = &mut refs[i];
        r.name = name.to_vec();
        r.sites = Some(bi);
        r.namp = stats::count_amplicon(&bed.refs[bi].1);
        r.amp = vec![stats::Amplicon::default(); bed.refs[bi].1.bp.len()];
        r.len = *len;
        let (Some(l), Some(g)) = (
            Stats::alloc(*len, r.namp, args.max_amp, args.max_amp_len),
            Stats::alloc(*len, r.namp, args.max_amp, args.max_amp_len),
        ) else {
            return;
        };
        r.lstats = Some(Box::new(l));
        r.gstats = Some(Box::new(g));
    }
    let mut offset = 0;
    for (i, r) in refs.iter_mut().enumerate() {
        let Some(bi) = r.sites else { continue };
        r.first_amp = offset;
        let mut namp = 0;
        if stats::bed2amplicon(
            &args,
            &bed.refs[bi].1,
            &mut r.amp,
            &mut namp,
            i == 0,
            &r.name.clone(),
            offset,
            &mut out,
        )
        .is_err()
        {
            return;
        }
        r.namp = namp;
        offset += namp;
    }
    let mut lookup = Lookup::default();
    for file in 0..2 {
        for r in refs.iter_mut() {
            if let Some(l) = r.lstats.as_deref_mut() {
                l.reset();
            }
        }
        let mut last = -9;
        for b in &recs {
            let tid = b.tid();
            if tid < 0 || tid as usize >= refs.len() {
                continue;
            }
            let r = &mut refs[tid as usize];
            if last != tid {
                last = tid;
                lookup.init(&args, r);
            }
            stats::accumulate(&args, r, &lookup, b);
        }
        let name = if file == 0 { &b"x"[..] } else { b"y" };
        let d = Dump {
            args: &args,
            kind: b'F',
            name,
            nfile: 2,
            nref: REFS.len(),
        };
        if stats::dump(&d, &mut refs, true, &mut out).is_err() {
            return;
        }
        stats::append_stats(&mut refs);
        out.clear();
    }
    let d = Dump {
        args: &args,
        kind: b'C',
        name: b"COMBINED",
        nfile: 2,
        nref: REFS.len(),
    };
    let _ = stats::dump(&d, &mut refs, false, &mut out);
}
