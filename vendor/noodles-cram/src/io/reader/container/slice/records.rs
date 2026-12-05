mod iter;
pub(super) mod record;

use noodles_sam::{self as sam, alignment::record::data::field::Tag};

use self::iter::Iter;
pub(super) use self::record::Record;
use super::ReferenceSequences;
use crate::{
    container::compression_header::preservation_map::SubstitutionMatrix,
    record::{Feature, data::field::Value},
};

/// Records in a slice.
#[derive(Debug)]
pub struct Records<'c> {
    pub(super) records: Vec<Record<'c>>,
    pub(super) header: &'c sam::Header,
    pub(super) reference_sequences: ReferenceSequences<'c>,
    pub(super) substitution_matrix: &'c SubstitutionMatrix,
    pub(super) data: Vec<(Tag, Value<'c>)>,
    pub(super) features: Vec<Feature<'c>>,
}

impl<'c> Records<'c> {
    /// Returns the number of records in the slice.
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Returns whether the slice has records.
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// samx patch: calls `f` on each record in order, dropping each slice record right after its
    /// call (while it is still in cache) instead of in a separate pass when the slice is dropped.
    /// Stops at the first `Ok(false)` or error, like a loop over [`Self::iter`].
    pub fn for_each_consume<F>(mut self, f: &mut F) -> std::io::Result<bool>
    where
        F: FnMut(&crate::Record<'_>) -> std::io::Result<bool>,
    {
        use std::ptr;

        let mut records = std::mem::take(&mut self.records);
        let len = records.len();
        let base = records.as_mut_ptr();
        // SAFETY: the loop below owns (and drops) the `len` records from here on; the vector only
        // frees its buffer. If `f` panics, the records not yet dropped leak (which is safe).
        unsafe { records.set_len(0) };

        for i in 0..len {
            // SAFETY: `i < len`, and records before `i` have been dropped (never read again).
            let record = unsafe { base.add(i) };
            let keep = {
                // SAFETY: record `i` is initialized and not yet dropped.
                let r = unsafe { &*record }.as_record(
                    self.header,
                    &self.reference_sequences,
                    self.substitution_matrix,
                    &self.data,
                    &self.features,
                );
                f(&r)
            };
            // SAFETY: record `i` is dropped once, after its last use (the borrow above ended).
            unsafe { ptr::drop_in_place(record) };
            if !matches!(keep, Ok(true)) {
                // SAFETY: records `i + 1..len` are initialized and dropped only here.
                unsafe {
                    ptr::drop_in_place(ptr::slice_from_raw_parts_mut(base.add(i + 1), len - i - 1))
                };
                return keep;
            }
        }

        Ok(true)
    }

    /// Returns an iterator over records in the slice.
    pub fn iter(&self) -> Iter<'_, 'c> {
        Iter {
            records: self.records.iter(),
            header: self.header,
            reference_sequences: &self.reference_sequences,
            substitution_matrix: self.substitution_matrix,
            data: &self.data,
            features: &self.features,
        }
    }
}

impl<'a, 'c> IntoIterator for &'a Records<'c> {
    type Item = crate::Record<'a>;
    type IntoIter = Iter<'a, 'c>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
