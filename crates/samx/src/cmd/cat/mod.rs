//! `samx cat`: a port of samtools 1.25 `cat` (`bam_cat.c`).

use anyhow::Result;

pub fn run(_args: &[String]) -> Result<u8> {
    eprintln!("samx cat: not implemented yet");
    Ok(1)
}

/// Fuzz entry point (fuzz/fuzz_targets/cat_records.rs). Must never panic.
pub fn fuzz(_data: &[u8]) {}
