pub(crate) mod block;
pub mod compression_header;
pub mod header;
pub mod slice;

use std::{
    io::{self, Read},
    iter,
};

use self::{block::read_block_as, header::read_header};
pub use self::{compression_header::read_compression_header, slice::Slice, slice::read_slice};
use crate::container::{CompressionHeader, Header};

/// A CRAM container.
#[derive(Default)]
pub struct Container {
    pub(crate) header: Header,
    pub(crate) src: Vec<u8>,
}

impl Container {
    /// Returns the header.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns the compression header.
    pub fn compression_header(&self) -> io::Result<CompressionHeader> {
        let end = self
            .header
            .landmarks
            .first()
            .copied()
            .unwrap_or(self.src.len());

        // samx patch: a landmark past the container body is an error (htslib), not a panic.
        let mut src = self.src.get(..end).ok_or_else(invalid_landmark)?;

        read_compression_header(&mut src)
    }

    /// Returns the iterator over slices.
    pub fn slices(&self) -> impl Iterator<Item = io::Result<Slice<'_>>> + '_ {
        let landmarks = &self.header.landmarks;
        let mut i = 0;

        iter::from_fn(move || {
            if i < landmarks.len() {
                let start = landmarks[i];
                i += 1;
                let end = landmarks.get(i).copied().unwrap_or(self.src.len());
                // samx patch: landmarks out of order or past the body are an error, not a panic.
                Some(
                    self.src
                        .get(start..end)
                        .ok_or_else(invalid_landmark)
                        .and_then(|mut src| read_slice(&mut src)),
                )
            } else {
                None
            }
        })
    }
}

fn invalid_landmark() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid container landmark")
}

pub fn read_container<R>(reader: &mut R, container: &mut Container) -> io::Result<usize>
where
    R: Read,
{
    match read_header(reader, &mut container.header)? {
        0 => Ok(0),
        len => {
            // samx patch: grow with the bytes actually read, so a short file that declares a
            // huge container length can't force a huge allocation.
            container.src.clear();
            let n = reader.take(len as u64).read_to_end(&mut container.src)?;
            if n != len {
                return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
            }
            Ok(len)
        }
    }
}
