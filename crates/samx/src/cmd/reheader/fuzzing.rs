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
