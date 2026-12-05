//! samx patch: htslib-style decode tables for rANS Nx16. One entry per (context, frequency slot)
//! holds the symbol, its frequency and `slot - cumulative frequency`, so a symbol costs one table
//! lookup instead of a symbol lookup plus two 256x256 frequency lookups. Built only when every
//! entry fits; otherwise the callers decode as before. The state arithmetic is the same modulo
//! 2^32 (what release builds compute).

use std::io;

use crate::codecs::rans_nx16::ALPHABET_SIZE;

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

/// The entries [`push_entries`] appends for `build_symbol_table(cumulative_frequencies, bits)`,
/// built one symbol run at a time: with non-decreasing cumulative frequencies, symbol `s < 255`
/// owns slots `[cf[s], cf[s + 1])` and 255 the rest (all clamped to `1 << bits`). Falls back to
/// the symbol table otherwise (cumulative frequencies that wrapped).
pub(super) fn push_context(
    frequencies: &[u32; ALPHABET_SIZE],
    cumulative_frequencies: &[u32; ALPHABET_SIZE],
    bits: u32,
    out: &mut Vec<Entry>,
) -> bool {
    let cf = cumulative_frequencies;
    if cf[0] != 0 || cf.windows(2).any(|w| w[0] > w[1]) {
        let symbols = super::build_symbol_table(cf, bits);
        return push_entries(frequencies, cf, &symbols, out);
    }
    let n = 1usize << bits;
    out.reserve(n);
    for s in 0..ALPHABET_SIZE {
        let start = (cf[s] as usize).min(n);
        let end = if s < ALPHABET_SIZE - 1 {
            (cf[s + 1] as usize).min(n)
        } else {
            n
        };
        if start >= end {
            continue;
        }
        // `start < end <= n` means `cf[s] == start`; every bias is below `n <= 1 << 15`.
        let Ok(freq) = u16::try_from(frequencies[s]) else {
            return false;
        };
        let sym = s as u8;
        out.extend((0..end - start).map(|b| Entry {
            freq,
            bias: b as u16,
            sym,
        }));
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
    let s = u32::from(e.freq)
        .wrapping_mul(s >> bits)
        .wrapping_add(u32::from(e.bias));
    // Branchless renormalization (whether a state renormalizes is data-dependent and
    // mispredicts often): the two bytes are read either way and kept only when needed.
    debug_assert!(*pos + 2 <= src.len());
    // SAFETY: the caller guarantees two readable bytes at `*pos`.
    let b = unsafe { src.as_ptr().add(*pos).cast::<[u8; 2]>().read_unaligned() };
    let renorm = s < (1 << 15);
    *pos += 2 * usize::from(renorm);
    let wide = (s << 16) + u32::from(u16::from_le_bytes(b));
    std::hint::select_unpredictable(renorm, wide, s)
}
