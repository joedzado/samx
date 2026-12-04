//! FASTA/FASTQ/BGZF bytes through index building, loading and region fetching: must never panic.
//! Input layout: `<region>\n<file bytes>`; the first line is the region to fetch.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::faidx::index::Format;
use samx_core::faidx::{Faidx, build3, parse_region};

fuzz_target!(|data: &[u8]| {
    let (region, body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    // Region parsing alone, against a fixed name table.
    let _ = parse_region(region, &|n| match n {
        b"chr1" => Some(0),
        b"a:b" => Some(1),
        b"a" => Some(2),
        _ => None,
    });

    let dir = std::env::temp_dir().join(format!("samx-faidx-fuzz-{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let path = dir.join("in.fa");
    let path = path.to_str().unwrap().to_string();
    if std::fs::write(&path, body).is_err() {
        return;
    }
    let _ = std::fs::remove_file(format!("{path}.fai"));
    let _ = std::fs::remove_file(format!("{path}.gzi"));
    if build3(&path, None, None).is_err() {
        return;
    }
    for fmt in [Format::Fasta, Format::Fastq] {
        if let Ok(mut f) = Faidx::load3(&path, None, None, fmt) {
            let _ = f.fetch(region);
            let _ = f.fetch_qual(region);
            let _ = f.line_length(region);
            if let Some(e) = f.index.entries.first() {
                let name = e.name.clone();
                let _ = f.fetch(&name);
            }
        }
    }
});
