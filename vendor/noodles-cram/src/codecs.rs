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

/// samx patch 45: one codec on one block, for codec-level fuzzing and regression tests. (On the
/// cram-write branch this module also holds the block encoders of patch 30.)
pub mod samx {
    use std::io;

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
