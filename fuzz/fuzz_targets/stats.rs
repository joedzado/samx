//! `flagstat` / `idxstats` inputs: the first byte picks the mode. Bit 0: the rest is an index file
//! (BAI/CSI/TBI, plain or compressed) to parse for its counts; otherwise it is an alignment
//! stream (SAM / BGZF-SAM / BAM / CRAM) whose core fields are read. Bit 1 (alignment mode): wrap
//! the rest in BGZF first so the fuzzer reaches the BAM record parser. Must never panic or hang.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::index::bgzf_compress;
use samx_core::stats::{StatReader, load_index_bytes};

fuzz_target!(|data: &[u8]| {
    let Some((&mode, rest)) = data.split_first() else {
        return;
    };
    if mode & 1 == 1 {
        if let Some(stats) = load_index_bytes(rest) {
            let _ = (stats.get(0), stats.get(1), stats.n_no_coor());
        }
        return;
    }
    let bytes = if mode & 2 == 2 {
        match bgzf_compress(rest) {
            Ok(z) => z,
            Err(_) => return,
        }
    } else {
        rest.to_vec()
    };
    let input: Box<dyn std::io::BufRead + Send> = Box::new(std::io::Cursor::new(bytes));
    let Ok(mut reader) = StatReader::from_input(input, usize::from(mode & 4 == 4), true) else {
        return;
    };
    let _ = reader.targets().len();
    let mut n = 0;
    let _ = reader.for_each(|_| {
        n += 1;
        n < 10_000
    });
});
