//! CRAM compression header (`cram_decode_compression_header`), its codecs (`cram_decoder_init`
//! and the `*_decode_init` functions), the codec descriptions (`cram_codec_describe`) and the
//! codec iteration order of `cram_codec_iter_next`. Only what `cram-size` needs: which blocks a
//! codec uses and what it looks like, never how it decodes.

use std::collections::HashMap;
use std::fmt::Write as _;

use super::cram::{Log, get32, get64};

/// `enum cram_external_type`, the parts used by the compression header.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Ty {
    Int,
    Byte,
    ByteArray,
    Block,
}

pub enum Codec {
    External(i32),
    Huffman {
        ncodes: i32,
        /// Sorted by (length, symbol), as htslib keeps them.
        codes: Vec<(i64, i32)>,
    },
    ByteArrayLen(Box<Codec>, Box<Codec>),
    ByteArrayStop {
        stop: u8,
        id: i32,
    },
    Beta {
        offset: i32,
        nbits: i32,
    },
    Subexp {
        offset: i32,
        k: i32,
    },
    Gamma(i32),
}

/// A header nests `BYTE_ARRAY_LEN` two levels at most in practice; this only stops hostile input
/// from exhausting the stack.
const MAX_DEPTH: u32 = 64;

/// `cram_encoding2str`
fn encoding_name(enc: i32) -> &'static str {
    match enc {
        0 => "NULL",
        1 => "EXTERNAL",
        2 => "GOLOMB",
        3 => "HUFFMAN",
        4 => "BYTE_ARRAY_LEN",
        5 => "BYTE_ARRAY_STOP",
        6 => "BETA",
        7 => "SUBEXP",
        8 => "GOLOMB_RICE",
        9 => "GAMMA",
        _ => "?",
    }
}

/// `cram_decoder_init`. `None` is any failure (logged as htslib logs it).
fn decoder(enc: i32, d: &[u8], ty: Ty, major: u8, depth: u32, log: Log) -> Option<Codec> {
    if depth > MAX_DEPTH {
        return None;
    }
    match enc {
        1 => external(d, log),
        3 => huffman(d, ty, log),
        4 => byte_array_len(d, ty, major, depth, log),
        5 => byte_array_stop(d, ty, major, log),
        6 => beta(d, ty, log),
        7 => subexp(d, ty, log),
        9 => gamma(d, ty, log),
        _ => {
            log.e(
                "cram_decoder_init",
                format_args!("Unimplemented codec of type {}", encoding_name(enc)),
            );
            None
        }
    }
}

fn external(d: &[u8], log: Log) -> Option<Codec> {
    let (mut cp, mut e) = (0, false);
    let id = (!d.is_empty()).then(|| get32(d, &mut cp, &mut e));
    match id {
        Some(id) if cp == d.len() => Some(Codec::External(id)),
        _ => {
            log.e(
                "cram_external_decode_init",
                format_args!("Malformed external header stream"),
            );
            None
        }
    }
}

fn beta(d: &[u8], ty: Ty, log: Log) -> Option<Codec> {
    const F: &str = "cram_beta_decode_init";
    if ty == Ty::Block {
        log.e(F, format_args!("BYTE_ARRAYs not supported by this codec"));
        return None;
    }
    let (mut cp, mut e) = (0, false);
    let offset = get32(d, &mut cp, &mut e);
    let mut nbits = -1;
    if cp < d.len() {
        nbits = get32(d, &mut cp, &mut e);
    }
    if cp != d.len() || !(0..=32).contains(&nbits) {
        log.e(F, format_args!("Malformed beta header stream"));
        return None;
    }
    Some(Codec::Beta { offset, nbits })
}

fn subexp(d: &[u8], ty: Ty, log: Log) -> Option<Codec> {
    const F: &str = "cram_subexp_decode_init";
    if ty != Ty::Int {
        log.e(F, format_args!("This codec only supports INT encodings"));
        return None;
    }
    let (mut cp, mut e) = (0, false);
    let offset = get32(d, &mut cp, &mut e);
    let k = get32(d, &mut cp, &mut e);
    if cp != d.len() || !(0..=31).contains(&k) {
        log.e(F, format_args!("Malformed subexp header stream"));
        return None;
    }
    Some(Codec::Subexp { offset, k })
}

fn gamma(d: &[u8], ty: Ty, log: Log) -> Option<Codec> {
    const F: &str = "cram_gamma_decode_init";
    if ty != Ty::Int {
        log.e(F, format_args!("This codec only supports INT encodings"));
        return None;
    }
    let (mut cp, mut e) = (0, false);
    let offset = (!d.is_empty()).then(|| get32(d, &mut cp, &mut e));
    match offset {
        Some(offset) if cp == d.len() => Some(Codec::Gamma(offset)),
        _ => {
            log.e(F, format_args!("Malformed gamma header stream"));
            None
        }
    }
}

fn byte_array_stop(d: &[u8], ty: Ty, major: u8, log: Log) -> Option<Codec> {
    const F: &str = "cram_byte_array_stop_decode_init";
    let malformed = || {
        log.e(F, format_args!("Malformed byte_array_stop header stream"));
        None
    };
    if d.len() < if major == 1 { 5 } else { 2 } {
        return malformed();
    }
    if !matches!(ty, Ty::Block | Ty::ByteArray) {
        log.e(
            F,
            format_args!("The byte_array_stop codec only supports BYTE_ARRAYs"),
        );
        return None;
    }
    let stop = d[0];
    let mut cp = 1;
    let mut e = false;
    let id = if major == 1 {
        cp = 5;
        i32::from_le_bytes([d[1], d[2], d[3], d[4]])
    } else {
        get32(d, &mut cp, &mut e)
    };
    if cp != d.len() || e {
        return malformed();
    }
    Some(Codec::ByteArrayStop { stop, id })
}

fn byte_array_len(d: &[u8], ty: Ty, major: u8, depth: u32, log: Log) -> Option<Codec> {
    let malformed = || {
        log.e(
            "cram_byte_array_len_decode_init",
            format_args!("Malformed byte_array_len header stream"),
        );
        None
    };
    let mut cp = 0;
    let mut e = false; // errors are ignored here: a failed read is 0, which no codec accepts
    // `Err(true)`: malformed; `Err(false)`: the sub-codec failed (it logged why).
    let mut part = |cp: &mut usize, ty: Ty| -> Result<Codec, bool> {
        let enc = get32(d, cp, &mut e);
        let sub = get32(d, cp, &mut e);
        if sub < 0 || ((d.len() - *cp) as i64) < sub as i64 {
            return Err(true);
        }
        let c =
            decoder(enc, &d[*cp..*cp + sub as usize], ty, major, depth + 1, log).ok_or(false)?;
        *cp += sub as usize;
        Ok(c)
    };
    let parts = part(&mut cp, Ty::Int).and_then(|len| Ok((len, part(&mut cp, ty)?)));
    match parts {
        Ok((len, val)) if cp == d.len() => Some(Codec::ByteArrayLen(Box::new(len), Box::new(val))),
        Ok(_) | Err(true) => malformed(),
        Err(false) => None,
    }
}

fn huffman(d: &[u8], ty: Ty, log: Log) -> Option<Codec> {
    const F: &str = "cram_huffman_decode_init";
    let malformed = || {
        log.e(F, format_args!("Malformed huffman header stream"));
        None
    };
    if ty == Ty::Block {
        log.e(F, format_args!("BYTE_ARRAYs not supported by this codec"));
        return None;
    }
    let (mut cp, mut err) = (0, false);
    let ncodes = get32(d, &mut cp, &mut err);
    if ncodes < 0 {
        log.e(
            F,
            format_args!("Invalid number of symbols in huffman stream"),
        );
        return None;
    }
    if ncodes >= 1_000_000 {
        return None;
    }
    if !matches!(ty, Ty::Int | Ty::Byte) {
        return malformed();
    }
    // Every symbol takes at least a byte, so a failed read ends the loops (the C code reads on,
    // getting zeros, and fails afterwards).
    let mut syms = Vec::new();
    for _ in 0..ncodes {
        syms.push(get32(d, &mut cp, &mut err) as i64);
        if err {
            break;
        }
    }
    if err {
        return malformed();
    }
    if get32(d, &mut cp, &mut err) != ncodes {
        return malformed();
    }
    if ncodes == 0 {
        return Some(Codec::Huffman {
            ncodes,
            codes: Vec::new(),
        });
    }
    let mut codes: Vec<(i64, i32)> = Vec::with_capacity(syms.len());
    let mut max_len = 0;
    for &s in &syms {
        let len = get32(d, &mut cp, &mut err);
        if err {
            break;
        }
        if len < 0 {
            log.e(F, format_args!("Huffman code length ({len}) is negative"));
            return malformed();
        }
        max_len = max_len.max(len);
        codes.push((s, len));
    }
    if err || cp != d.len() || max_len >= ncodes {
        return malformed();
    }
    if max_len > 31 {
        log.e(
            F,
            format_args!("Huffman code length ({max_len}) is greater than maximum supported (31)"),
        );
        return malformed();
    }
    codes.sort_unstable_by_key(|&(s, l)| (l, s));
    // Canonical code assignment, only for the failures it can raise.
    let (mut val, mut last_len, mut max_val) = (-1i32, 0i32, 0u32);
    for &(_, len) in &codes {
        val = val.wrapping_add(1);
        if val as u32 > max_val {
            return malformed();
        }
        if len > last_len {
            val = val.wrapping_shl((len - last_len) as u32);
            last_len = len;
            max_val = (1u32 << len) - 1;
        }
    }
    Some(Codec::Huffman { ncodes, codes })
}

impl Codec {
    /// `cram_codec_to_id`: the content id, -1 for CORE, -2 for none.
    fn id(&self) -> i32 {
        match self {
            Codec::Huffman { ncodes, .. } => {
                if *ncodes == 1 {
                    -2
                } else {
                    -1
                }
            }
            Codec::Beta { .. } | Codec::Subexp { .. } | Codec::Gamma(_) => -1,
            Codec::External(id) => *id,
            Codec::ByteArrayLen(l, _) => l.id(),
            Codec::ByteArrayStop { id, .. } => *id,
        }
    }

    /// `cram_codec_get_content_ids`
    pub fn ids(&self) -> [i32; 2] {
        match self {
            Codec::ByteArrayLen(l, v) => [l.id(), v.id()],
            c => [c.id(), -2],
        }
    }

    /// `cram_codec_describe`
    pub fn describe(&self, s: &mut String) {
        match self {
            Codec::External(id) => {
                let _ = write!(s, "EXTERNAL(id={id})");
            }
            Codec::Beta { offset, nbits } => {
                let _ = write!(s, "BETA(offset={offset}, nbits={nbits})");
            }
            Codec::Subexp { offset, k } => {
                let _ = write!(s, "SUBEXP(offset={offset},k={k})");
            }
            Codec::Gamma(offset) => {
                let _ = write!(s, "GAMMA(offset={offset})");
            }
            Codec::ByteArrayStop { stop, id } => {
                let _ = write!(s, "BYTE_ARRAY_STOP(stop={stop},id={id})");
            }
            Codec::ByteArrayLen(l, v) => {
                s.push_str("BYTE_ARRAY_LEN(len_codec={");
                l.describe(s);
                s.push_str("},val_codec={");
                v.describe(s);
                s.push('}');
            }
            Codec::Huffman { ncodes, codes } => {
                // No describe function is set for an empty code table.
                if *ncodes == 0 {
                    s.push('?');
                    return;
                }
                s.push_str("HUFFMAN(codes={");
                for (n, (sym, _)) in codes.iter().enumerate() {
                    let _ = write!(s, "{}{sym}", if n > 0 { "," } else { "" });
                }
                s.push_str("},lengths={");
                for (n, (_, len)) in codes.iter().enumerate() {
                    let _ = write!(s, "{}{len}", if n > 0 { "," } else { "" });
                }
                s.push_str("})");
            }
        }
    }
}

/// Data series with a codec, in `enum cram_DS_ID` order (the order `cram_codec_iter_next` walks
/// `hdr->codecs[]`), with the type `cram_decode_compression_header` decodes each as.
const SERIES: [([u8; 2], Ty); 30] = [
    (*b"RN", Ty::Block),
    (*b"QS", Ty::Byte),
    (*b"IN", Ty::ByteArray),
    (*b"SC", Ty::ByteArray),
    (*b"BF", Ty::Int),
    (*b"CF", Ty::Int),
    (*b"AP", Ty::Int),
    (*b"RG", Ty::Int),
    (*b"MQ", Ty::Int),
    (*b"NS", Ty::Int),
    (*b"MF", Ty::Int),
    (*b"TS", Ty::Int),
    (*b"NP", Ty::Int),
    (*b"NF", Ty::Int),
    (*b"RL", Ty::Int),
    (*b"FN", Ty::Int),
    (*b"FC", Ty::Byte),
    (*b"FP", Ty::Int),
    (*b"DL", Ty::Int),
    (*b"BA", Ty::Byte),
    (*b"BS", Ty::Byte),
    (*b"TL", Ty::Int),
    (*b"RI", Ty::Int),
    (*b"RS", Ty::Int),
    (*b"PD", Ty::Int),
    (*b"HC", Ty::Int),
    (*b"BB", Ty::ByteArray),
    (*b"QQ", Ty::ByteArray),
    (*b"TN", Ty::Int),
    (*b"TC", Ty::Byte),
];

const MAP_HASH: usize = 32;

pub struct CompHeader {
    codecs: [Option<Codec>; 30],
    /// `tag_encoding_map` buckets, in insertion order (htslib walks each bucket newest first).
    tags: [Vec<(i32, Codec)>; MAP_HASH],
}

impl CompHeader {
    /// `cram_codec_iter_next`: every codec with its data-series key, series first, then tags.
    pub fn codecs(&self) -> impl Iterator<Item = (i32, &Codec)> {
        let series = self
            .codecs
            .iter()
            .zip(SERIES.iter())
            .filter_map(|(c, (k, _))| {
                c.as_ref()
                    .map(|c| (256 * i32::from(k[0]) + i32::from(k[1]), c))
            });
        let tags = self
            .tags
            .iter()
            .flat_map(|b| b.iter().rev().map(|(k, c)| (*k, c)));
        series.chain(tags)
    }

    /// `cram_describe_encodings`; `None` when no codec produced any text (htslib then prints
    /// a null string).
    pub fn describe(&self) -> Vec<u8> {
        let mut out = Vec::new();
        for (key, c) in self.codecs() {
            let mut ks = Vec::with_capacity(3);
            if key >> 16 != 0 {
                ks.push((key >> 16) as u8);
            }
            ks.push((key >> 8) as u8);
            ks.push(key as u8);
            out.push(b'\t');
            out.extend(ks.iter().take_while(|&&b| b != 0));
            out.push(b'\t');
            let mut s = String::new();
            c.describe(&mut s);
            out.extend_from_slice(s.as_bytes());
            out.push(b'\n');
        }
        out
    }
}

/// `cram_decode_compression_header` on the (uncompressed) block payload.
pub fn decode(d: &[u8], major: u8, log: Log) -> Option<CompHeader> {
    const F: &str = "cram_decode_compression_header";
    let mut cp = 0usize;
    let mut err = false;
    let end = d.len();
    let left = |cp: usize| (end - cp) as i64;

    if major == 1 {
        for _ in 0..4 {
            get32(d, &mut cp, &mut err);
        }
        let nl = get32(d, &mut cp, &mut err);
        if nl < 0 || left(cp) < nl as i64 {
            return None;
        }
        for _ in 0..nl {
            get32(d, &mut cp, &mut err);
        }
    }

    // Preservation map
    let map_size = get32(d, &mut cp, &mut err);
    let start = cp;
    let count = get32(d, &mut cp, &mut err);
    // A tag dictionary is held (`h->TD_blk`): one with a non-zero size was decoded.
    let mut td_held = false;
    for _ in 0..count.max(0) {
        if left(cp) < 3 {
            return None;
        }
        let key = [d[cp], d[cp + 1]];
        cp += 2;
        match &key {
            b"SM" => {
                if left(cp) < 5 {
                    return None;
                }
                cp += 5;
            }
            b"TD" => {
                // cram_decode_TD: a zero size (or a failed read of it) takes no data.
                if td_held {
                    log.w(
                        "cram_decode_TD",
                        format_args!("More than one TD block found in compression header"),
                    );
                    td_held = false;
                }
                let mut td_err = false; // local to cram_decode_TD
                let blk = get32(d, &mut cp, &mut td_err);
                if blk != 0 {
                    if blk < 0 || left(cp) < blk as i64 {
                        return None;
                    }
                    cp += blk as usize;
                    td_held = true;
                }
            }
            b"MI" | b"UI" | b"PI" | b"RN" | b"AP" | b"RR" | b"QO" => cp += 1,
            _ => {
                let mut m = b"Unrecognised preservation map key ".to_vec();
                m.extend_from_slice(&key);
                log.line(b'W', F, &m);
                cp += 1; // guess a byte
            }
        }
    }
    if (cp - start) as i64 != map_size as i64 {
        return None;
    }

    // Record encoding map
    let map_size = get32(d, &mut cp, &mut err);
    let start = cp;
    let count = get32(d, &mut cp, &mut err);
    let mut codecs: [Option<Codec>; 30] = std::array::from_fn(|_| None);
    for _ in 0..count.max(0) {
        if left(cp) < 4 {
            return None;
        }
        let key = [d[cp], d[cp + 1]];
        cp += 2;
        let enc = get32(d, &mut cp, &mut err);
        let size = get32(d, &mut cp, &mut err);
        if enc == 0 {
            continue; // E_NULL: skipped without its size, as htslib does
        }
        if size < 0 || left(cp) < size as i64 {
            return None;
        }
        let size = size as usize;
        // `%.2s`: the key up to a NUL
        let shown: Vec<u8> = key.iter().copied().take_while(|&b| b != 0).collect();
        match SERIES.iter().position(|(k, _)| *k == key) {
            Some(i) => {
                if codecs[i].is_some() {
                    let mut m = b"Codec for key ".to_vec();
                    m.extend_from_slice(&shown);
                    m.extend_from_slice(b" defined more than once");
                    log.line(b'W', F, &m);
                }
                codecs[i] = Some(decoder(enc, &d[cp..cp + size], SERIES[i].1, major, 0, log)?);
            }
            None if &key == b"TM" || &key == b"TV" => {}
            None => {
                let mut m = b"Unrecognised key: ".to_vec();
                m.extend_from_slice(&shown);
                log.line(b'W', F, &m);
            }
        }
        cp += size;
    }
    if (cp - start) as i64 != map_size as i64 {
        return None;
    }

    // Tag encoding map
    let map_size = get32(d, &mut cp, &mut err);
    let start = cp;
    let count = get32(d, &mut cp, &mut err);
    let mut tags: [Vec<(i32, Codec)>; MAP_HASH] = std::array::from_fn(|_| Vec::new());
    for _ in 0..count.max(0) {
        if left(cp) < 6 {
            return None;
        }
        let key = get32(d, &mut cp, &mut err);
        let enc = get32(d, &mut cp, &mut err);
        let size = get32(d, &mut cp, &mut err);
        if size < 0 || left(cp) < size as i64 {
            return None;
        }
        let codec = decoder(enc, &d[cp..cp + size as usize], Ty::Block, major, 0, log)?;
        cp += size as usize;
        let k0 = (key >> 16) as u8 as usize;
        let k1 = (key >> 8) as u8 as usize;
        tags[(k0 * 3 + k1) & (MAP_HASH - 1)].push((key, codec));
    }
    if err || (cp - start) as i64 != map_size as i64 {
        return None;
    }
    Some(CompHeader { codecs, tags })
}

/// `cram_cid2ds_t`: block content id to the data series using it, accumulated over containers.
#[derive(Default)]
pub struct Cid2Ds {
    /// Series in the order they were added; htslib's lists run newest first.
    map: HashMap<i32, Vec<i32>>,
}

impl Cid2Ds {
    /// `cram_update_cid2ds_map`
    pub fn update(&mut self, hdr: &CompHeader) {
        for (key, codec) in hdr.codecs() {
            for id in codec.ids() {
                if id > -2 {
                    let l = self.map.entry(id).or_default();
                    if !l.contains(&key) {
                        l.push(key);
                    }
                }
            }
        }
    }

    /// `cram_cid2ds_query`
    pub fn query(&self, id: i32) -> impl Iterator<Item = i32> + '_ {
        self.map
            .get(&id)
            .into_iter()
            .flat_map(|l| l.iter().rev().copied())
    }
}

/// What `cram_decode_slice_header` yields that `cram-size` uses.
pub struct SliceHdr {
    pub ref_base_id: i32,
    pub num_blocks: i32,
}

/// `cram_decode_slice_header` on the (uncompressed) payload of a block of type `ctype`.
pub fn slice_header(d: &[u8], ctype: u8, major: u8, log: Log) -> Option<SliceHdr> {
    if ctype != 2 && ctype != 3 {
        return None;
    }
    let mapped = ctype == 2;
    let (mut cp, mut err) = (0, false);
    if mapped {
        get32(d, &mut cp, &mut err); // reference id
        let start = get32(d, &mut cp, &mut err);
        let span = get32(d, &mut cp, &mut err);
        if start < 0 || span < 0 {
            log.e(
                "cram_decode_slice_header",
                format_args!(
                    "Negative values not permitted for header sequence start or span fields"
                ),
            );
            return None;
        }
    }
    get32(d, &mut cp, &mut err); // number of records
    if major == 2 {
        get32(d, &mut cp, &mut err);
    } else if major >= 3 {
        get64(d, &mut cp, &mut err);
    }
    let num_blocks = get32(d, &mut cp, &mut err);
    let num_ids = get32(d, &mut cp, &mut err);
    if !(1..10000).contains(&num_ids) || !(1..10000).contains(&num_blocks) {
        return None;
    }
    for _ in 0..num_ids {
        get32(d, &mut cp, &mut err);
    }
    if err {
        return None;
    }
    let mut ref_base_id = 0;
    if mapped {
        ref_base_id = get32(d, &mut cp, &mut err);
    }
    if major != 1 && d.len() - cp < 16 {
        return None;
    }
    (!err).then_some(SliceHdr {
        ref_base_id,
        num_blocks,
    })
}
