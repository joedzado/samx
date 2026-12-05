//! `samx collate`: a port of samtools 1.25 `collate` (`bamshuf.c`).

use anyhow::Result;

pub fn run(_args: &[String]) -> Result<u8> {
    eprintln!("samx collate: not implemented yet");
    Ok(1)
}

/// Fuzz entry point (fuzz/fuzz_targets/collate_records.rs). Must never panic.
pub fn fuzz(_data: &[u8]) {}
