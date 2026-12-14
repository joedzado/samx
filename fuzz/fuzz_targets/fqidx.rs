//! FASTQ `.fai` index building (`build3`) and loading/fetching (`Faidx::load3` with
//! `Format::Fastq`, `fetch`, `fetch_qual`, `fetch_seq64`, `fetch_seq_whole`) on arbitrary bytes:
//! must never panic or OOM.
//! Input layout: `<mode><region>\n<file bytes>`.
#![no_main]

use std::path::PathBuf;
use std::sync::OnceLock;

use libfuzzer_sys::fuzz_target;
use samx_core::faidx::index::{Format, read_fai};
use samx_core::faidx::{Faidx, build3};
use samx_core::index::bgzf_compress;

const MAX_INPUT: usize = 1 << 20;

fn scratch() -> Option<&'static PathBuf> {
    static DIR: OnceLock<Option<PathBuf>> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = std::env::temp_dir().join(format!("samx-fqidx-fuzz-{}", std::process::id()));
        std::fs::create_dir_all(&d).ok().map(|_| d)
    })
    .as_ref()
}

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let (region, body) = match rest.iter().position(|&b| b == b'\n') {
        Some(p) => (&rest[..p], &rest[p + 1..]),
        None => (rest, &rest[..0]),
    };
    if body.len() > MAX_INPUT {
        return;
    }

    if mode & 1 != 0 {
        let _ = read_fai(body, "in.fq.fai", Format::Fastq);
    }

    let Some(dir) = scratch() else {
        return;
    };
    let path = dir.join("in.fq");
    let path_str = path.to_string_lossy();
    let _ = std::fs::remove_file(format!("{path_str}.fai"));
    let _ = std::fs::remove_file(format!("{path_str}.gzi"));

    let raw = if mode & 4 != 0 && !body.starts_with(b"@") {
        let mut prefixed = Vec::with_capacity(body.len() + 4);
        prefixed.extend_from_slice(b"@r1\n");
        prefixed.extend_from_slice(body);
        prefixed
    } else {
        body.to_vec()
    };
    let written = if mode & 2 != 0 {
        match bgzf_compress(&raw) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        raw
    };
    if std::fs::write(&path, written).is_err() {
        return;
    }

    if build3(&path, None, None).is_err() {
        return;
    }
    let Ok(mut fq) = Faidx::load3(&path_str, None, None, Format::Fastq) else {
        return;
    };
    let _ = fq.fetch(region);
    let _ = fq.fetch_qual(region);
    let _ = fq.line_length(region);

    let names: Vec<(Vec<u8>, u64)> = fq
        .index
        .entries
        .iter()
        .take(4)
        .map(|e| (e.name.clone(), e.len))
        .collect();
    for (name, len) in names {
        let _ = fq.fetch(&name);
        let _ = fq.fetch_qual(&name);
        let _ = fq.fetch_seq_whole(&name);
        let _ = fq.fetch_seq64(&name, 0, len.min(1024) as i64);
        let sub = format!("{}:1-16", String::from_utf8_lossy(&name));
        let _ = fq.fetch(sub.as_bytes());
        let _ = fq.fetch_qual(sub.as_bytes());
    }
});
