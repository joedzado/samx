//! samx patch: htslib-style decode tables for rANS Nx16. One entry per (context, frequency slot)
//! holds the symbol, its frequency and `slot - cumulative frequency`, so a symbol costs one table
//! lookup instead of a symbol lookup plus two 256x256 frequency lookups. Built only when every
//! entry fits; otherwise the callers decode as before. The state arithmetic is the same modulo
//! 2^32 (what release builds compute).

use std::io;

#[derive(Clone, Copy, Default)]
pub(super) struct Entry {
    pub(super) freq: u16,
    pub(super) bias: u16,
    pub(super) sym: u8,
}

/// Append the `1 << bits` entries of one context: for slot `f`, the symbol the table lookup gives
/// (`symbols[f]`), its frequency and `f - cumulative frequency`. `false` if one does not fit.
pub(super) fn push_entries(
    frequencies: &[u32],
    cumulative_frequencies: &[u32],
    symbols: &[u8],
    out: &mut Vec<Entry>,
) -> bool {
    out.reserve(symbols.len());
    for (f, &sym) in symbols.iter().enumerate() {
        let s = usize::from(sym);
        let (freq, cum) = (frequencies[s], cumulative_frequencies[s]);
        let Some(bias) = (f as u32).checked_sub(cum) else {
            return false;
        };
        let (Ok(freq), Ok(bias)) = (u16::try_from(freq), u16::try_from(bias)) else {
            return false;
        };
        out.push(Entry { freq, bias, sym });
    }
    true
}

/// `state_step` then `state_renormalize`, reading from `src` at `*pos`.
#[inline(always)]
pub(super) fn step(s: u32, e: Entry, bits: u32, src: &[u8], pos: &mut usize) -> io::Result<u32> {
    let mut s = u32::from(e.freq)
        .wrapping_mul(s >> bits)
        .wrapping_add(u32::from(e.bias));
    if s < (1 << 15) {
        let Some(b) = src.get(*pos..*pos + 2) else {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        };
        s = (s << 16) + u32::from(u16::from_le_bytes([b[0], b[1]]));
        *pos += 2;
    }
    Ok(s)
}

/// [`step`] when the caller has checked that `src[*pos..]` holds at least two bytes for every
/// renormalization this step may do (one).
///
/// # Safety
///
/// `*pos + 2 <= src.len()`.
#[inline(always)]
pub(super) unsafe fn step_unchecked(s: u32, e: Entry, bits: u32, src: &[u8], pos: &mut usize) -> u32 {
    let mut s = u32::from(e.freq)
        .wrapping_mul(s >> bits)
        .wrapping_add(u32::from(e.bias));
    if s < (1 << 15) {
        debug_assert!(*pos + 2 <= src.len());
        // SAFETY: the caller guarantees two readable bytes at `*pos`.
        let b = unsafe { src.as_ptr().add(*pos).cast::<[u8; 2]>().read_unaligned() };
        s = (s << 16) + u32::from(u16::from_le_bytes(b));
        *pos += 2;
    }
    s
}
