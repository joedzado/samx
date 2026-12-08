//! Entry point for the `reheader_input` fuzz target (not a public API).

use std::io::{Cursor, Read};

use samx_core::header::Header;

use super::{BamIn, Input, cram, cram_header_text, detect, finish_header, looks_like_sam};

const NEW: &[u8] = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:a\tLN:1000\n@CO\tnew header\n";

/// Input layout: one option byte, then a file. The file is detected as `reheader` does; a BAM
/// has its header read and the remaining BGZF blocks walked; a CRAM has its file definition and
/// header container read, the header decoded, the in-place rewrite and the new file head built
/// for a short and a long header, and its containers walked block by block. The file is also
/// tried as a SAM header source. Must never panic.
pub fn fuzz_input(data: &[u8]) {
    let (bits, file) = match data {
        [b, rest @ ..] => (*b, rest),
        [] => return,
    };
    if looks_like_sam(file) {
        let _ = Header::from_text(file.to_vec());
    }
    let r: Box<dyn Read> = Box::new(Cursor::new(file.to_vec()));
    let Ok(input) = detect(r) else {
        return;
    };
    let new = if bits & 1 != 0 {
        let mut t = NEW.to_vec();
        for i in 0..usize::from(bits >> 1) {
            t.extend_from_slice(format!("@CO\tpadding {i}\n").as_bytes());
        }
        t
    } else {
        NEW.to_vec()
    };
    match input {
        Input::Bam(mut b) => bam(&mut b),
        Input::Cram(mut r) => {
            let Ok(head) = cram::read_head(&mut r) else {
                return;
            };
            if let Ok(mut h) = cram_header_text(&head) {
                let _ = finish_header(&mut h, true, Some("samx reheader fuzz"));
            }
            if matches!(head.major, 2 | 3) {
                let _ = cram::inplace(&head, &new);
                let _ = cram::new_head(head.major, head.minor, &new);
                let _ = cram::eof_container(head.major);
            }
            // cram_reheader's container walk.
            while let Ok(Some((c, _))) = cram::read_container(&mut r, head.major) {
                let _ = c.store(head.major);
                for _ in 0..c.num_blocks.min(1 << 16) {
                    if cram::copy_block(&mut r, head.major).is_err() {
                        return;
                    }
                }
            }
        }
        Input::Other => {}
    }
}

fn bam<R: Read>(b: &mut BamIn<R>) {
    if let Ok(mut h) = b.read_header() {
        let _ = finish_header(&mut h, false, Some("samx reheader fuzz"));
        let _ = h.to_bam_bytes();
    }
    while let Ok(Some(_)) = super::read_bgzf_block(&mut b.r) {}
}

/// Input layout for the `reheader_m5` fuzz target: one option byte, then header text, `.fai`
/// text and FASTA bytes separated by `0xfe` bytes. The files go into a per-process scratch
/// directory; `UR:@` in the header becomes the FASTA's path (option bit 0: as `file:<path>`;
/// bit 1: no `.fai`, so it is built; bit 2: BGZF-looking FASTA name `x.fa.gz`). Then the CRAM
/// header's @SQ M5 tags are filled in as `reheader` does. Must never panic.
pub fn fuzz_m5(data: &[u8]) {
    let (bits, rest) = match data {
        [b, rest @ ..] => (*b, rest),
        [] => return,
    };
    let mut parts = rest.splitn(3, |&b| b == 0xfe);
    let (Some(hdr), Some(fai), Some(fasta)) = (parts.next(), parts.next(), parts.next()) else {
        return;
    };
    let dir = std::env::temp_dir().join(format!("samx-fuzz-m5-{}", std::process::id()));
    if std::fs::create_dir_all(&dir).is_err() {
        return;
    }
    let fa = dir.join(if bits & 4 != 0 { "x.fa.gz" } else { "x.fa" });
    let fa_s = fa.to_string_lossy().into_owned();
    let fai_p = format!("{fa_s}.fai");
    let _ = std::fs::remove_file(format!("{fa_s}.gzi"));
    if std::fs::write(&fa, fasta).is_err() {
        return;
    }
    if bits & 2 != 0 {
        let _ = std::fs::remove_file(&fai_p);
    } else if std::fs::write(&fai_p, fai).is_err() {
        return;
    }
    let ur = if bits & 1 != 0 {
        format!("UR:file:{fa_s}")
    } else {
        format!("UR:{fa_s}")
    };
    let mut text = Vec::with_capacity(hdr.len() + 64);
    let mut i = 0;
    while i < hdr.len() {
        if hdr[i..].starts_with(b"UR:@") {
            text.extend_from_slice(ur.as_bytes());
            i += 4;
        } else {
            text.push(hdr[i]);
            i += 1;
        }
    }
    let Ok(mut h) = Header::from_text(text) else {
        return;
    };
    let _ = super::m5::fill(&mut h);
}
