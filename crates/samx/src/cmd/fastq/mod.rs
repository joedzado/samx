//! `samx fastq` / `samx fasta`: a port of samtools 1.25 `bam2fq` (`bam_fastq.c`).

use anyhow::Result;

/// `samtools fastq`.
pub fn run(_args: &[String]) -> Result<u8> {
    eprintln!("samx fastq: not implemented yet");
    Ok(1)
}

/// `samtools fasta`.
pub fn run_fasta(_args: &[String]) -> Result<u8> {
    eprintln!("samx fasta: not implemented yet");
    Ok(1)
}

/// Fuzz entry point (fuzz/fuzz_targets/fastq_records.rs). Must never panic.
pub fn fuzz(_data: &[u8]) {}
