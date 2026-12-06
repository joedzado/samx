use std::io;

use super::{
    build_symbol_table,
    fast::{Entry, push_context, step, step_unchecked},
    order_0, read_alphabet, read_states, split_off, state_cumulative_frequency, state_renormalize,
    state_step,
};
use crate::{
    codecs::rans_nx16::ALPHABET_SIZE,
    io::reader::num::{read_u8, read_uint7, read_uint7_as},
};

type Frequencies = [[u32; ALPHABET_SIZE]; ALPHABET_SIZE];
type CumulativeFrequencies = Frequencies;

pub fn decode(src: &mut &[u8], dst: &mut [u8], state_count: usize) -> io::Result<()> {
    // samx patch: parse the frequency table straight into packed decode tables (see `fast`); the
    // 256x256 frequency arrays are only built when an entry does not fit.
    let start = *src;
    if let Some((bits, entries, offsets)) = read_fast_tables(src)? {
        let mut states = read_states(src, state_count)?;
        return match state_count {
            4 => decode_fast::<4>(src, dst, &states, bits, &entries, &offsets),
            32 => decode_fast::<32>(src, dst, &states, bits, &entries, &offsets),
            _ => decode_fast_any(src, dst, &mut states, bits, &entries, &offsets),
        };
    }
    *src = start;

    let mut frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];
    let bits = read_frequencies(src, &mut frequencies)?;
    let cumulative_frequencies = build_cumulative_frequencies(&frequencies);
    let mut states = read_states(src, state_count)?;
    let mut prev_syms = vec![0; state_count];

    // samx patch: per-context frequency -> symbol tables, only for contexts that have symbols; an
    // empty context decodes every frequency as 255 (what the linear scan returned).
    let empty = vec![255u8; 1 << bits];
    let tables: Vec<Option<Vec<u8>>> = frequencies
        .iter()
        .zip(&cumulative_frequencies)
        .map(|(f, cf)| f.iter().any(|&n| n != 0).then(|| build_symbol_table(cf, bits)))
        .collect();
    let symbol = |k: usize, f: u32| -> u8 {
        tables[k].as_deref().unwrap_or(&empty)[f as usize]
    };

    let chunk_size = dst.len() / state_count;

    for i in 0..chunk_size {
        for (j, (state, prev_sym)) in states.iter_mut().zip(&mut prev_syms).enumerate() {
            let k = usize::from(*prev_sym);

            let f = state_cumulative_frequency(*state, bits);
            let sym = symbol(k, f);

            dst[j * chunk_size + i] = sym;

            let l = usize::from(sym);

            *state = state_step(
                *state,
                frequencies[k][l],
                cumulative_frequencies[k][l],
                bits,
            );

            *state = state_renormalize(*state, src)?;

            *prev_sym = sym;
        }
    }

    let last_chunk = &mut dst[chunk_size * state_count..];
    let mut state = *states.last().unwrap();
    let mut prev_sym = *prev_syms.last().unwrap();

    for d in last_chunk {
        let k = usize::from(prev_sym);
        let f = state_cumulative_frequency(state, bits);
        let sym = symbol(k, f);

        *d = sym;

        let l = usize::from(sym);
        state = state_step(state, frequencies[k][l], cumulative_frequencies[k][l], bits);
        state = state_renormalize(state, src)?;

        prev_sym = sym;
    }

    Ok(())
}

/// The frequency table read into packed decode tables, one per context with symbols plus one
/// shared by the empty contexts: `(bits, entries, offset of each context's table)`. `None` (with
/// `src` partly read) if an entry does not fit; parse errors are those of `read_frequencies`.
#[allow(clippy::type_complexity)]
fn read_fast_tables(
    src: &mut &[u8],
) -> io::Result<Option<(u32, Vec<Entry>, [usize; ALPHABET_SIZE])>> {
    const STATE_COUNT: usize = 4;

    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    if is_compressed {
        let uncompressed_size = read_uint7_as(src)?;
        let compressed_size = read_uint7_as(src)?;
        let mut compressed_data = split_off(src, compressed_size)?;
        // samx patch: htslib's order-0 decode rejects `INT_MAX` bytes or more.
        super::check_size(uncompressed_size)?;
        let mut buf = vec![0; uncompressed_size];
        order_0::decode(&mut compressed_data, &mut buf, STATE_COUNT)?;
        read_context_tables(&mut &buf[..], bits)
    } else {
        read_context_tables(src, bits)
    }
}

/// The per-context frequency tables of [`read_fast_tables`], read from `table`.
#[allow(clippy::type_complexity)]
fn read_context_tables(
    table: &mut &[u8],
    bits: u32,
) -> io::Result<Option<(u32, Vec<Entry>, [usize; ALPHABET_SIZE])>> {
    let alphabet = read_alphabet(table)?;
    let mut entries = Vec::new();
    let mut offsets = [usize::MAX; ALPHABET_SIZE];

    for (ctx, _) in alphabet.iter().enumerate().filter(|(_, a)| **a) {
        let mut fs = [0; ALPHABET_SIZE];
        let mut iter = alphabet.iter().zip(fs.iter_mut()).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(table)?;

            if *f == 0 {
                let n = read_u8(table).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        normalize_context(&mut fs, bits)?;

        if fs.iter().any(|&x| x != 0) {
            let cf = order_0::build_cumulative_frequencies(&fs);
            offsets[ctx] = entries.len();
            if !push_context(&fs, &cf, bits, &mut entries) {
                return Ok(None);
            }
        }
    }

    if offsets.contains(&usize::MAX) {
        // An empty context decodes every slot as 255 (what the linear scan returned).
        let at = entries.len();
        let zeros = [0; ALPHABET_SIZE];
        if !push_context(&zeros, &zeros, bits, &mut entries) {
            return Ok(None);
        }
        for o in offsets.iter_mut().filter(|o| **o == usize::MAX) {
            *o = at;
        }
    }

    Ok(Some((bits, entries, offsets)))
}

/// The decode loop over packed tables, with `N` interleaved states.
fn decode_fast<const N: usize>(
    src: &mut &[u8],
    dst: &mut [u8],
    states: &[u32],
    bits: u32,
    entries: &[Entry],
    offsets: &[usize; ALPHABET_SIZE],
) -> io::Result<()> {
    let buf = *src;
    let mut pos = 0;
    let mask = (1u32 << bits) - 1;
    let mut st: [u32; N] = states.try_into().expect("N states");
    let mut prev = [0u8; N];
    let chunk_size = dst.len() / N;
    let (body, last_chunk) = dst.split_at_mut(chunk_size * N);
    let entry = |prev: u8, state: u32| -> Entry {
        let k = offsets[usize::from(prev)] + (state & mask) as usize;
        debug_assert!(k < entries.len());
        // SAFETY: every context's table starts at its offset and has `1 << bits` entries, and
        // `state & mask < 1 << bits`.
        unsafe { *entries.get_unchecked(k) }
    };

    for i in 0..chunk_size {
        if pos + 2 * N <= buf.len() {
            // Each of the N steps reads at most two bytes.
            for j in 0..N {
                let e = entry(prev[j], st[j]);
                // SAFETY: `j * chunk_size + i < N * chunk_size == body.len()`.
                unsafe { *body.get_unchecked_mut(j * chunk_size + i) = e.sym };
                // SAFETY: at most `2 * N` bytes are read after `pos` in this round.
                st[j] = unsafe { step_unchecked(st[j], e, bits, buf, &mut pos) };
                prev[j] = e.sym;
            }
        } else {
            for j in 0..N {
                let e = entry(prev[j], st[j]);
                // SAFETY: as above.
                unsafe { *body.get_unchecked_mut(j * chunk_size + i) = e.sym };
                st[j] = step(st[j], e, bits, buf, &mut pos)?;
                prev[j] = e.sym;
            }
        }
    }

    let (mut state, mut prev_sym) = (st[N - 1], prev[N - 1]);

    for d in last_chunk {
        let e = entry(prev_sym, state);
        *d = e.sym;
        state = step(state, e, bits, buf, &mut pos)?;
        prev_sym = e.sym;
    }

    *src = &buf[pos..];
    Ok(())
}

/// [`decode_fast`] for any number of states.
fn decode_fast_any(
    src: &mut &[u8],
    dst: &mut [u8],
    states: &mut [u32],
    bits: u32,
    entries: &[Entry],
    offsets: &[usize; ALPHABET_SIZE],
) -> io::Result<()> {
    let buf = *src;
    let mut pos = 0;
    let mask = (1u32 << bits) - 1;
    let state_count = states.len();
    let mut prev_syms = vec![0u8; state_count];
    let chunk_size = dst.len() / state_count;
    let (body, last_chunk) = dst.split_at_mut(chunk_size * state_count);

    for i in 0..chunk_size {
        for (j, (state, prev_sym)) in states.iter_mut().zip(&mut prev_syms).enumerate() {
            let e = entries[offsets[usize::from(*prev_sym)] + (*state & mask) as usize];
            body[j * chunk_size + i] = e.sym;
            *state = step(*state, e, bits, buf, &mut pos)?;
            *prev_sym = e.sym;
        }
    }

    let mut state = *states.last().unwrap();
    let mut prev_sym = *prev_syms.last().unwrap();

    for d in last_chunk {
        let e = entries[offsets[usize::from(prev_sym)] + (state & mask) as usize];
        *d = e.sym;
        state = step(state, e, bits, buf, &mut pos)?;
        prev_sym = e.sym;
    }

    *src = &buf[pos..];
    Ok(())
}

fn read_frequencies(src: &mut &[u8], frequencies: &mut Frequencies) -> io::Result<u32> {
    const STATE_COUNT: usize = 4;

    let n = read_u8(src)?;
    let bits = u32::from(n >> 4);
    let is_compressed = (n & 0x01) != 0;

    if is_compressed {
        let uncompressed_size = read_uint7_as(src)?;
        let compressed_size = read_uint7_as(src)?;
        let mut compressed_data = split_off(src, compressed_size)?;
        super::check_size(uncompressed_size)?;
        let mut dst = vec![0; uncompressed_size];
        order_0::decode(&mut compressed_data, &mut dst, STATE_COUNT)?;
        read_frequencies_inner(&mut &dst[..], frequencies, bits)?;
    } else {
        read_frequencies_inner(src, frequencies, bits)?;
    }

    Ok(bits)
}

fn read_frequencies_inner(
    src: &mut &[u8],
    frequencies: &mut Frequencies,
    bits: u32,
) -> io::Result<()> {
    let alphabet = read_alphabet(src)?;

    for (_, fs) in alphabet.iter().zip(frequencies).filter(|(a, _)| **a) {
        let mut iter = alphabet.iter().zip(fs.iter_mut()).filter(|(b, _)| **b);

        while let Some((_, f)) = iter.next() {
            *f = read_uint7(src)?;

            if *f == 0 {
                let n = read_u8(src).map(usize::from)?;
                for _ in iter.by_ref().take(n) {}
            }
        }

        normalize_context(fs, bits)?;
    }

    Ok(())
}

/// samx patch: as htslib, a context whose frequencies add up to 0 (in wrapping arithmetic) is
/// skipped (left empty); any other is normalized and must then add up to exactly `1 << bits`.
fn normalize_context(fs: &mut [u32; ALPHABET_SIZE], bits: u32) -> io::Result<()> {
    if fs.iter().fold(0u32, |a, &f| a.wrapping_add(f)) == 0 {
        *fs = [0; ALPHABET_SIZE];
        return Ok(());
    }

    order_0::normalize_frequencies(fs, bits);
    super::check_frequencies(fs, bits)
}

fn build_cumulative_frequencies(frequencies: &Frequencies) -> CumulativeFrequencies {
    let mut cumulative_frequencies = [[0; ALPHABET_SIZE]; ALPHABET_SIZE];

    for (f, g) in frequencies.iter().zip(&mut cumulative_frequencies) {
        *g = order_0::build_cumulative_frequencies(f);
    }

    cumulative_frequencies
}
