//! `samx tview` for the fuzz crate.
//!
//! - [`fuzz_tview`]: arbitrary BAM bytes (layout as `mpileup`'s target: three option bytes, then
//!   the uncompressed BAM stream). The BAM, a FASTA made from its header and its index go to a
//!   per-process scratch directory and `-d T` / `-d H` run on them with options and a `-p`
//!   region from the option bytes: the input thread, the pileup engine, the level allocator, the
//!   consensus caller and both writers. Output is built but not printed.
//! - [`fuzz_region`]: arbitrary bytes as a `-p` region against a header whose names contain
//!   `:`, `-` and `AN:` aliases.
//!
//! Must never panic.

use samx_core::header::Header;

use super::region::{Names, parse_region};
use crate::cmd::consensus::fuzzing::{fasta, index, refs, stage};
use crate::cmd::mpileup::fuzzing::small;

pub fn fuzz_tview(data: &[u8]) {
    let Some(([o0, o1, o2], z)) = crate::cmd::depth::fuzzing::prepare(data) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(rs) = refs(&z) else { return };
    let fa = fasta(&rs, o2, o2 & 0x80 != 0);
    let Some((bam, fasta)) = stage(&z, &fa) else {
        return;
    };
    index(&bam);
    let p = |x: &std::path::Path| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = Vec::new();
    a.push("-d".into());
    a.push(if o0 & 1 != 0 { "H" } else { "T" }.into());
    if o0 & 2 != 0 {
        a.push("-i".into());
    }
    // Widths 1 to 300, or the default 80.
    if o0 & 4 != 0 {
        a.push("-w".into());
        a.push((1 + u32::from(o1) + u32::from(o2 & 0x2f)).to_string());
    }
    if o0 & 8 != 0 && !rs.is_empty() {
        let (name, len) = &rs[usize::from(o1) % rs.len()];
        let name = String::from_utf8_lossy(name);
        let at = if *len > 0 {
            i64::from(o2) * 37 % (len + 50) - 20
        } else {
            i64::from(o2)
        };
        let r = match o0 >> 6 {
            0 => format!("{name}:{at}"),
            1 => format!("{{{name}}}:{}-", at.max(0)),
            2 => format!("{name}:-{}", at.abs()),
            _ => name.to_string(),
        };
        a.push("-p".into());
        a.push(r);
    }
    if o0 & 16 != 0 {
        a.push("-s".into());
        a.push(if o1 & 1 != 0 { "grp1" } else { "x" }.into());
    }
    a.push(p(&bam));
    if o0 & 32 != 0 {
        a.push(p(&fasta));
    }
    // No decode threads: detached BGZF workers read as leaks to LeakSanitizer.
    let _ = super::run_impl(&a, 0, false);
}

pub fn fuzz_region(data: &[u8]) {
    static HDR: &[u8] = b"@SQ\tSN:chr1\tLN:1000\tAN:1,one\n\
        @SQ\tSN:chr1:100-200\tLN:500\n\
        @SQ\tSN:chr2\tLN:2000000000\n\
        @SQ\tSN:x.y\tLN:10\n\
        @SQ\tSN:a|b-c\tLN:10\n";
    let Ok(h) = Header::from_text(HDR.to_vec()) else {
        return;
    };
    let names = Names::new(&h);
    if let Some((tid, beg, end)) = parse_region(data, &names) {
        assert!((0..5).contains(&tid));
        let _ = (beg, end);
    }
}
