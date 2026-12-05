//! `samx reference` for the fuzz crate. The first byte picks the input: odd, the rest is a CRAM
//! file for `-e` (the container, slice and block parser of `embed.rs`, every codec of the
//! embedded reference block and, with an index from `samx index`, the `.crai` query); even, the
//! rest is `mpileup`'s layout (three option bytes, then an uncompressed BAM stream) for MD:Z mode,
//! optionally indexed and with a region. Must never panic.

use std::path::PathBuf;

use crate::cmd::consensus::fuzzing::{index, refs, stage};
use crate::cmd::mpileup::fuzzing::{scratch, small};

pub fn fuzz_reference(data: &[u8]) {
    let Some((&o, rest)) = data.split_first() else {
        return;
    };
    let p = |x: &PathBuf| x.to_string_lossy().into_owned();
    let mut a: Vec<String> = vec!["-o".into(), "/dev/null".into()];
    if o & 1 != 0 {
        let Some(dir) = scratch() else {
            return;
        };
        let cram = dir.join("in.cram");
        let _ = std::fs::remove_file(dir.join("in.cram.crai"));
        if std::fs::write(&cram, rest).is_err() {
            return;
        }
        a.push("-e".into());
        if o & 2 != 0 {
            a.push("-q".into());
        }
        if o & 4 != 0 {
            // A .crai from samx index, then a region (names of the seed files), so the crai
            // loader and its query run on what the fuzzer made.
            index(&cram);
            let r = [
                "r1",
                "r1:3-8",
                "r2:1-5",
                "*",
                ".",
                "17:100-200",
                "17",
                "r3:20-",
            ];
            a.push("-r".into());
            a.push(r[usize::from(o >> 3) % r.len()].into());
        }
        a.push(p(&cram));
        let _ = super::run_threads(&a, 0);
        return;
    }
    let Some(([o0, _, o2], z)) = crate::cmd::depth::fuzzing::prepare(rest) else {
        return;
    };
    if !small(&z) {
        return;
    }
    let Some(refs) = refs(&z) else {
        return;
    };
    let Some((bam, _)) = stage(&z, b"") else {
        return;
    };
    if o0 & 1 != 0 {
        a.push("-q".into());
    }
    if o0 & 2 != 0 {
        index(&bam);
        let r = match (o0 >> 2 & 3, refs.get(usize::from(o2) % refs.len().max(1))) {
            (0, Some((name, _))) => String::from_utf8_lossy(name).into_owned(),
            (1, Some((name, len))) => {
                format!(
                    "{}:{}-{}",
                    String::from_utf8_lossy(name),
                    1 + len / 3,
                    len / 2 + 2
                )
            }
            (2, _) => ".".into(),
            _ => "*".into(),
        };
        a.push("-r".into());
        a.push(r);
    }
    a.push(p(&bam));
    let _ = super::run_threads(&a, 0);
}
