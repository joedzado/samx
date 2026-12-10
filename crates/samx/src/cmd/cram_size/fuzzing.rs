//! `samx cram-size` on arbitrary bytes, for the fuzz crate: the whole report (plain, verbose and
//! with encodings) on an in-memory file, written to a sink. Checksums are not verified, so the
//! fuzzer does not have to compute them. Must never panic.

use std::io;

use super::cram::{Reader, SliceSrc};

pub fn fuzz(data: &[u8]) {
    for (verbose, encodings) in [(false, false), (true, true)] {
        let mut rd = Reader::new(SliceSrc::new(data));
        rd.check_crc = false;
        rd.quiet = true;
        super::cram_size(rd, &mut io::sink(), verbose, encodings, "-", false);
    }
}

#[cfg(test)]
mod tests {
    /// Byte flips, truncations and splices of real and synthetic files must never panic.
    #[test]
    fn mutated_files() {
        let dir = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/small/cram_size/"
        );
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut rnd = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        for name in [
            "s_base30",
            "s_base31",
            "s_base21",
            "s_v1",
            "s_methods31",
            "mpileup.1",
            "r_archive",
            "s_multi30",
        ] {
            let Ok(orig) = std::fs::read(format!("{dir}{name}.cram")) else {
                continue;
            };
            super::fuzz(&orig);
            for _ in 0..400 {
                let mut d = orig.clone();
                for _ in 0..1 + rnd() % 4 {
                    let i = (rnd() % d.len() as u64) as usize;
                    d[i] = rnd() as u8;
                }
                if rnd() % 4 == 0 {
                    d.truncate((rnd() % d.len() as u64) as usize);
                }
                super::fuzz(&d);
            }
        }
    }
}
