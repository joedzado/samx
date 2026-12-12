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

/// Run `f` over `items` in contiguous chunks, one chunk per entry of `states` (each thread's own
/// scratch state), on scoped threads; the first chunk runs on the calling thread. `items` keep
/// their order, so per-item results can be read back in file order afterwards. Chunks hold at
/// least `CHUNK_MIN` items, so a small batch runs on fewer threads (one: the calling thread)
/// instead of paying a thread start per few items.
pub fn chunked<T: Send, S: Send>(
    items: &mut [T],
    states: &mut [S],
    f: impl Fn(&mut [T], &mut S) + Sync,
) {
    const CHUNK_MIN: usize = 64;
    if items.is_empty() || states.is_empty() {
        return;
    }
    let use_states = states.len().min(items.len().div_ceil(CHUNK_MIN));
    let states = &mut states[..use_states];
    let per = items.len().div_ceil(states.len()).max(1);
    let mut jobs = items.chunks_mut(per).zip(states.iter_mut());
    let Some((first, s0)) = jobs.next() else {
        return;
    };
    std::thread::scope(|sc| {
        let f = &f;
        for (chunk, s) in jobs {
            sc.spawn(move || f(chunk, s));
        }
        f(first, s0);
    });
}
