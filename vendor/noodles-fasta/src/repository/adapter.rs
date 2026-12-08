use std::io;

use crate::Record;

/// A repository adapter.
pub trait Adapter: Send + Sync {
    /// Returns the record with the given name.
    fn get(&mut self, name: &[u8]) -> Option<io::Result<Record>>;

    /// samx patch: the length of the sequence with the given name, when the adapter knows it
    /// without reading the sequence (an indexed FASTA). `None`: unknown (the default).
    fn length(&mut self, _name: &[u8]) -> Option<usize> {
        None
    }

    /// samx patch: the bases `start..end` (0-based, half-open, within the sequence) of the
    /// sequence with the given name, exactly as [`Self::get`] would return them, read without
    /// reading the whole sequence. `None`: not available this way (the default), so the caller
    /// reads the whole sequence.
    fn get_range(&mut self, _name: &[u8], _start: usize, _end: usize) -> Option<io::Result<Vec<u8>>> {
        None
    }
}
