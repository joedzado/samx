//! `samx_core::region::IndexedReader` on arbitrary `(data_bytes, index_bytes, region_str)` splits:
//! BAM+BAI, BAM+CSI, and CRAM+CRAI region parsing, seeking, `query`, `query_multi`, `query_raw`,
//! and `query_multi_raw`. Must never panic or OOM.
//! Input layout: `<mode><region>\n<u16_le data_len><data_bytes><index_bytes>`.
#![no_main]

use std::path::PathBuf;
use std::sync::OnceLock;

use libfuzzer_sys::fuzz_target;
use samx_core::index::bgzf_compress;
use samx_core::io::ReaderOptions;
use samx_core::region::{IndexedReader, Region, parse};

const MAX_INDEX: usize = 1 << 18;
const MAX_QUERY_RECORDS: usize = 1024;

fn scratch() -> Option<&'static PathBuf> {
    static DIR: OnceLock<Option<PathBuf>> = OnceLock::new();
    DIR.get_or_init(|| {
        let d = std::env::temp_dir().join(format!("samx-idxq-fuzz-{}", std::process::id()));
        std::fs::create_dir_all(&d).ok().map(|_| d)
    })
    .as_ref()
}

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    let (region_bytes, payload) = match rest.iter().position(|&b| b == b'\n') {
        Some(p) => (&rest[..p.min(256)], &rest[p + 1..]),
        None => (&rest[..rest.len().min(256)], &rest[..0]),
    };
    let (data_bytes, index_bytes) = if let Some((len_le, tail)) = payload.split_first_chunk::<2>() {
        let n = usize::from(u16::from_le_bytes(*len_le)).min(tail.len());
        (&tail[..n], &tail[n..])
    } else {
        (payload, &payload[..0])
    };
    if index_bytes.len() > MAX_INDEX {
        return;
    }

    let Some(dir) = scratch() else {
        return;
    };
    for name in [
        "in.bam",
        "in.bam.bai",
        "in.bam.csi",
        "in.cram",
        "in.cram.crai",
    ] {
        let _ = std::fs::remove_file(dir.join(name));
    }

    let kind = mode & 3;
    let is_cram = kind == 2;
    let data_path = dir.join(if is_cram { "in.cram" } else { "in.bam" });
    let written_data = if !is_cram && mode & 4 != 0 {
        match bgzf_compress(data_bytes) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        data_bytes.to_vec()
    };
    if std::fs::write(&data_path, written_data).is_err() {
        return;
    }

    let idx_path = match kind {
        0 | 3 => dir.join("in.bam.bai"),
        1 => dir.join("in.bam.csi"),
        _ => dir.join("in.cram.crai"),
    };
    let written_idx = if is_cram {
        if mode & 8 != 0 {
            match bgzf_compress(index_bytes) {
                Ok(z) => z,
                Err(_) => return,
            }
        } else if index_bytes.starts_with(&[0x1f, 0x8b]) {
            // Avoid unbounded gzip inflation on synthetic CRAI bombs; non-gzip tests error path.
            return;
        } else {
            index_bytes.to_vec()
        }
    } else if kind == 1 && mode & 8 != 0 {
        match bgzf_compress(index_bytes) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        index_bytes.to_vec()
    };
    if std::fs::write(&idx_path, written_idx).is_err() {
        return;
    }

    let opts = ReaderOptions {
        threads: 0,
        minimal: mode & 16 != 0,
        ..Default::default()
    };
    let data_str = data_path.to_string_lossy();
    let idx_str = idx_path.to_string_lossy();
    let idx_arg = if kind == 3 {
        None
    } else {
        Some(idx_str.as_ref())
    };
    let Ok(mut reader) = IndexedReader::open(&data_str, idx_arg, &opts) else {
        return;
    };
    if mode & 32 != 0 {
        reader.set_decode_md(false);
    }
    let Ok(header) = reader.read_header() else {
        return;
    };
    let _ = reader.unmapped_query_fails();

    let region_str = String::from_utf8_lossy(region_bytes);
    let parsed_reg = parse(&region_str, &header).ok();

    let mut regions = Vec::new();
    if let Some(r) = parsed_reg.clone() {
        regions.push(r);
    }
    if let Some((name, rs)) = header.parsed().reference_sequences().iter().next() {
        let len = usize::from(rs.length()) as u64;
        regions.push(Region::Ref {
            name: name.as_slice().to_vec(),
            start: 1,
            end: Some(len.clamp(1, 1024)),
        });
    }
    regions.push(Region::Unmapped);
    if mode & 128 != 0 {
        regions.push(Region::All);
    }

    let primary = parsed_reg
        .or_else(|| regions.first().cloned())
        .unwrap_or(Region::Unmapped);

    let mut n = 0usize;
    let _ = reader.query(&header, &primary, |_| {
        n += 1;
        Ok(n < MAX_QUERY_RECORDS)
    });
    n = 0;
    let _ = reader.query_multi(&header, &regions, |_| {
        n += 1;
        Ok(n < MAX_QUERY_RECORDS)
    });

    if mode & 64 != 0 {
        n = 0;
        let _ = reader.query_raw(&header, &primary, |_| {
            n += 1;
            Ok(n < MAX_QUERY_RECORDS)
        });
        n = 0;
        let _ = reader.query_multi_raw(&header, &regions, |_| {
            n += 1;
            Ok(n < MAX_QUERY_RECORDS)
        });
    }
});
