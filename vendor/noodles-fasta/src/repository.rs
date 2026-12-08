//! Sequence repository and adapters.

mod adapter;
pub mod adapters;

pub use self::adapter::Adapter;

use std::{
    collections::HashMap,
    fmt, io,
    sync::{Arc, RwLock},
};

use super::record::Sequence;

struct AdapterCache {
    adapter: Box<dyn Adapter>,
    cache: HashMap<Vec<u8>, Arc<Sequence>>,
}

/// A caching sequence repository.
pub struct Repository(Arc<RwLock<AdapterCache>>);

impl Repository {
    /// Creates a sequence repository.
    pub fn new<A>(adapter: A) -> Self
    where
        A: Adapter + 'static,
    {
        Self(Arc::new(RwLock::new(AdapterCache {
            adapter: Box::new(adapter),
            cache: HashMap::new(),
        })))
    }

    /// Returns the sequence of the given name.
    pub fn get(&self, name: &[u8]) -> Option<io::Result<Arc<Sequence>>> {
        {
            let lock = self.0.read().unwrap();

            if let Some(sequence) = lock.cache.get(name) {
                return Some(Ok(Arc::clone(sequence)));
            }
        }

        let mut lock = self.0.write().unwrap();

        let record = match lock.adapter.get(name)? {
            Ok(record) => record,
            Err(e) => return Some(Err(e)),
        };

        // samx patch: the sequence is moved into the cache, not copied.
        let s = lock
            .cache
            .entry(name.into())
            .or_insert_with(|| Arc::new(record.into_sequence()));

        Some(Ok(Arc::clone(s)))
    }

    /// samx patch: the bases `start..=end` (1-based) of the sequence with the given name, as
    /// htslib's `cram_get_ref` loads them: the whole sequence (cached, as [`Self::get`]) when it
    /// is cached already, when the range covers at least half of it, or when the adapter cannot
    /// read part of a sequence; otherwise only the range (not cached). The range is clamped to
    /// the sequence's end.
    pub fn get_range(&self, name: &[u8], start: usize, end: usize) -> Option<io::Result<Range>> {
        {
            let lock = self.0.read().unwrap();
            if let Some(sequence) = lock.cache.get(name) {
                return Some(Ok(Range::Whole(Arc::clone(sequence))));
            }
        }
        {
            let mut lock = self.0.write().unwrap();
            if let Some(length) = lock.adapter.length(name) {
                let lo = start.saturating_sub(1);
                let hi = end.min(length);
                if lo < hi && 2 * (hi - lo) < length {
                    match lock.adapter.get_range(name, lo, hi) {
                        Some(Ok(bases)) => return Some(Ok(Range::Part(bases))),
                        Some(Err(e)) => return Some(Err(e)),
                        None => {}
                    }
                }
            }
        }
        self.get(name).map(|r| r.map(Range::Whole))
    }

    /// Returns the number of cached sequences.
    pub fn len(&self) -> usize {
        self.0.read().unwrap().cache.len()
    }

    /// Returns whether any sequences are cached.
    pub fn is_empty(&self) -> bool {
        self.0.read().unwrap().cache.is_empty()
    }

    /// Clears the sequence cache.
    pub fn clear(&self) {
        self.0.write().unwrap().cache.clear();
    }
}

/// samx patch: what [`Repository::get_range`] returns.
#[derive(Debug)]
pub enum Range {
    /// The whole sequence (the range is at `start - 1..end` in it).
    Whole(Arc<Sequence>),
    /// The bases of the range only (`bases[0]` is at 1-based position `start`).
    Part(Vec<u8>),
}

impl Clone for Repository {
    fn clone(&self) -> Self {
        Self(self.0.clone())
    }
}

impl fmt::Debug for Repository {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Repository")
            .field("cache", &self.0.read().unwrap().cache)
            .finish()
    }
}

impl Default for Repository {
    fn default() -> Self {
        Self::new(adapters::Empty::new())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Record,
        record::{Definition, Sequence},
    };

    #[test]
    fn test_get() -> io::Result<()> {
        let sq0 = Record::new(
            Definition::new("sq0", None),
            Sequence::from(b"ACGT".to_vec()),
        );
        let repository = Repository::new(vec![sq0.clone()]);

        assert_eq!(
            repository.get(b"sq0").transpose()?,
            Some(Arc::new(sq0.sequence().clone()))
        );
        assert_eq!(repository.get(b"sq1").transpose()?, None);

        Ok(())
    }
}
