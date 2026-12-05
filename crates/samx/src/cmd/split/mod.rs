//! `samx split`: a port of samtools 1.25 `split` (`bam_split.c`).

use anyhow::Result;

pub fn run(_args: &[String]) -> Result<u8> {
    eprintln!("samx split: not implemented yet");
    Ok(1)
}

/// Fuzz entry point (fuzz/fuzz_targets/split_records.rs). Must never panic.
pub fn fuzz(_data: &[u8]) {}
