use std::io;

use super::{
    build_symbol_table, read_alphabet, read_states, state_cumulative_frequency, state_renormalize,
    state_step,
};
use crate::{codecs::rans_nx16::ALPHABET_SIZE, io::reader::num::read_uint7};

const NORMALIZATION_BITS: u32 = 12;

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    let frequencies = read_frequencies(src)?;
    let cumulative_frequencies = build_cumulative_frequencies(&frequencies);
    let symbols = build_symbol_table(&cumulative_frequencies, NORMALIZATION_BITS);

    let mut states = read_states(src, state_count)?;

    // samx patch: packed decode table (see `fast`).
    let mut entries = Vec::new();
    if super::fast::push_entries(&frequencies, &cumulative_frequencies, &symbols, &mut entries) {
        return match states.len() {
            4 => decode_fast::<4>(src, dst, &states, &entries),
            32 => decode_fast::<32>(src, dst, &states, &entries),
            _ => {
                let buf = *src;
                let mut pos = 0;
                let mask = (1u32 << NORMALIZATION_BITS) - 1;
                for chunk in dst.chunks_mut(states.len()) {
                    for (d, state) in chunk.iter_mut().zip(states.iter_mut()) {
                        let e = entries[(*state & mask) as usize];
                        *d = e.sym;
                        *state = super::fast::step(*state, e, NORMALIZATION_BITS, buf, &mut pos)?;
                    }
                }
                *src = &buf[pos..];
                Ok(())
            }
        };
    }

    for chunk in dst.chunks_mut(states.len()) {
        for (d, state) in chunk.iter_mut().zip(states.iter_mut()) {
            let f = state_cumulative_frequency(*state, NORMALIZATION_BITS);
            let sym = symbols[f as usize];

            *d = sym;

            let i = usize::from(sym);

            *state = state_step(
                *state,
                frequencies[i],
                cumulative_frequencies[i],
                NORMALIZATION_BITS,
            );

            *state = state_renormalize(*state, src)?;
        }
    }

    Ok(())
}

/// The fast loop with `N` interleaved states (`entries` has `1 << NORMALIZATION_BITS` entries).
fn decode_fast<const N: usize>(
    src: &mut &[u8],
    dst: &mut [u8],
    states: &[u32],
    entries: &[super::fast::Entry],
) -> io::Result<()> {
    const MASK: u32 = (1 << NORMALIZATION_BITS) - 1;
    assert_eq!(entries.len(), 1 << NORMALIZATION_BITS);
    let entry = |state: u32| {
        // SAFETY: `state & MASK < 1 << NORMALIZATION_BITS == entries.len()`.
        unsafe { *entries.get_unchecked((state & MASK) as usize) }
    };
    let buf = *src;
    let mut pos = 0;
    let mut st: [u32; N] = states.try_into().expect("N states");
    let mut chunks = dst.chunks_exact_mut(N);
    for chunk in &mut chunks {
        if pos + 2 * N <= buf.len() {
            // Each of the N steps reads at most two bytes.
            for (d, s) in chunk.iter_mut().zip(st.iter_mut()) {
                let e = entry(*s);
                *d = e.sym;
                // SAFETY: at most `2 * N` bytes are read after `pos` in this round.
                *s = unsafe { super::fast::step_unchecked(*s, e, NORMALIZATION_BITS, buf, &mut pos) };
            }
        } else {
            for (d, s) in chunk.iter_mut().zip(st.iter_mut()) {
                let e = entry(*s);
                *d = e.sym;
                *s = super::fast::step(*s, e, NORMALIZATION_BITS, buf, &mut pos)?;
            }
        }
    }
    for (d, s) in chunks.into_remainder().iter_mut().zip(st.iter_mut()) {
        let e = entry(*s);
        *d = e.sym;
        *s = super::fast::step(*s, e, NORMALIZATION_BITS, buf, &mut pos)?;
    }
    *src = &buf[pos..];
    Ok(())
}

pub fn normalize_frequencies(frequencies: &mut [u32; ALPHABET_SIZE], bits: u32) {
    // samx patch: htslib adds them up in wrapping integer arithmetic.
    let mut sum = frequencies.iter().fold(0u32, |a, &f| a.wrapping_add(f));

    if sum == 0 || sum == (1 << bits) {
        return;
    }

    let mut shift = 0;

    while sum < (1 << bits) {
        sum *= 2;
        shift += 1;
    }

    for f in frequencies {
        *f <<= shift;
    }
}

fn read_frequencies(src: &mut &[u8]) -> io::Result<[u32; ALPHABET_SIZE]> {
    let alphabet = read_alphabet(src)?;

    let mut frequencies = [0; ALPHABET_SIZE];

    for (i, frequency) in alphabet.iter().zip(&mut frequencies) {
        if *i {
            *frequency = read_uint7(src)?;
        }
    }

    normalize_frequencies(&mut frequencies, NORMALIZATION_BITS);
    super::check_frequencies(&frequencies, NORMALIZATION_BITS)?;

    Ok(frequencies)
}

pub(super) fn build_cumulative_frequencies(
    frequencies: &[u32; ALPHABET_SIZE],
) -> [u32; ALPHABET_SIZE] {
    let mut cumulative_frequencies = [0; ALPHABET_SIZE];

    let mut f = cumulative_frequencies[0];

    for (next_f, g) in cumulative_frequencies[1..].iter_mut().zip(frequencies) {
        *next_f = f + g;
        f = *next_f;
    }

    cumulative_frequencies
}
