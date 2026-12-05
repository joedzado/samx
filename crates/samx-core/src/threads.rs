//! Default thread use (Ravi, 2026-12-05): without `-@`, samx uses a few threads, `min(4, cores)`
//! in total, where samtools uses one.
//!
//! The extra threads may only make samx faster. Everything observable stays as single-threaded
//! samtools behaves without `-@`: output bytes, BGZF block boundaries, index offsets, `-m` memory
//! per thread and temporary files, messages and exit codes. Where htslib's threaded code paths
//! produce different output, the default threads must follow the single-threaded result; an
//! explicit `-@ N` keeps samtools' `-@ N` behaviour.

/// Total threads samx uses when `-@` is not given.
pub const DEFAULT_MAX_THREADS: usize = 4;

/// Extra worker threads (samtools' `-@` meaning: threads besides the main one) to use when `-@`
/// was not given.
pub fn default_extra() -> usize {
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    cores.min(DEFAULT_MAX_THREADS).saturating_sub(1)
}
