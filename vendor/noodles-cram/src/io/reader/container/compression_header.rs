mod data_series_encodings;
mod encoding;
mod preservation_map;
mod tag_encodings;

use std::io;

use self::{
    data_series_encodings::read_data_series_encodings,
    encoding::{read_byte_array_encoding, read_byte_encoding, read_integer_encoding},
    preservation_map::read_preservation_map,
    tag_encodings::read_tag_encodings,
};
use super::read_block_as_with;
use crate::container::{CompressionHeader, block::ContentType};

/// Reads a compression header (samx patch: CRAM 2.x block framing when `legacy`).
pub fn read_compression_header_with(src: &mut &[u8], legacy: bool) -> io::Result<CompressionHeader> {
    let block = read_block_as_with(src, ContentType::CompressionHeader, legacy)?;
    let buf = block.decode()?;
    read_compression_header_inner(&mut &buf[..])
}

fn read_compression_header_inner(src: &mut &[u8]) -> io::Result<CompressionHeader> {
    let preservation_map = read_preservation_map(src)?;
    let data_series_encodings = read_data_series_encodings(src)?;
    let tag_encodings = read_tag_encodings(src)?;

    Ok(CompressionHeader::new(
        preservation_map,
        data_series_encodings,
        tag_encodings,
    ))
}
