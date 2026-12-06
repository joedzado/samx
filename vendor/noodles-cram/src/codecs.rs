//! CRAM block content codecs.

pub mod aac;
pub(crate) mod bzip2;
pub(crate) mod fqzcomp;
pub(crate) mod gzip;
pub(crate) mod lzma;
pub(crate) mod name_tokenizer;
pub mod rans_4x8;
pub mod rans_nx16;

/// A CRAM block content encoder.
#[derive(Clone, Debug)]
pub enum Encoder {
    /// gzip
    Gzip(flate2::Compression),
    /// bzip2
    Bzip2(::bzip2::Compression),
    /// xz
    Lzma(u32),
    /// rANS 4x8
    Rans4x8(rans_4x8::Order),
    /// rANS Nx16
    RansNx16(rans_nx16::Flags),
    /// adaptive arithmetic coder
    AdaptiveArithmeticCoding(aac::Flags),
    /// name tokenizer
    NameTokenizer,
    /// fqzcomp
    Fqzcomp,
}

/// Block encoders for samx's CRAM writer (samx patch 30): each returns the encoded block
/// content for one compression method; samx patch 45 adds `decode`, one codec on one block, for
/// codec-level fuzzing and regression tests.
pub mod samx {
    use std::io;

    /// rANS 4x8, order 0 or 1 (order 1 needs at least 4 bytes).
    pub fn rans4x8(order1: bool, src: &[u8]) -> io::Result<Vec<u8>> {
        let order = if order1 {
            super::rans_4x8::Order::One
        } else {
            super::rans_4x8::Order::Zero
        };
        super::rans_4x8::encode(order, src)
    }

    /// rANS Nx16 decoding (for samx's encoder tests).
    pub fn rans_nx16_decode(src: &[u8], uncompressed_size: usize) -> io::Result<Vec<u8>> {
        super::rans_nx16::decode(src, uncompressed_size)
    }

    /// rANS Nx16 with the given flags byte.
    pub fn rans_nx16(flags: u8, src: &[u8]) -> io::Result<Vec<u8>> {
        super::rans_nx16::encode(super::rans_nx16::Flags::from_bits_truncate(flags), src)
    }

    /// Adaptive arithmetic coding with the given flags byte.
    pub fn arith(flags: u8, src: &[u8]) -> io::Result<Vec<u8>> {
        super::aac::encode(super::aac::Flags::from_bits_truncate(flags), src)
    }

    /// Name tokenizer (tok3) over NUL-terminated names.
    pub fn tok3(src: &[u8]) -> io::Result<Vec<u8>> {
        super::name_tokenizer::encode(src)
    }

    /// fqzcomp over quality strings of the given lengths.
    pub fn fqzcomp(lens: &[usize], src: &[u8]) -> io::Result<Vec<u8>> {
        super::fqzcomp::encode(lens, src)
    }

    /// bzip2 at the given level (1-9).
    pub fn bzip2(level: u32, src: &[u8]) -> io::Result<Vec<u8>> {
        super::bzip2::encode(::bzip2::Compression::new(level.clamp(1, 9)), src)
    }

    /// LZMA (xz) at the given preset (0-9).
    pub fn lzma(level: u32, src: &[u8]) -> io::Result<Vec<u8>> {
        super::lzma::encode(level.min(9), src)
    }

    /// Decode with one of CRAM's own codecs, `method % 5`: rANS 4x8, rANS Nx16, arithmetic
    /// coding, fqzcomp, tok3 (for codec-level fuzzing and regression tests).
    pub fn decode(method: u8, src: &[u8], uncompressed_size: usize) -> io::Result<Vec<u8>> {
        match method % 5 {
            0 => super::rans_4x8::decode(src),
            1 => super::rans_nx16::decode(src, uncompressed_size),
            2 => super::aac::decode(src, uncompressed_size),
            3 => super::fqzcomp::decode(src),
            _ => super::name_tokenizer::decode(src),
        }
    }
}
