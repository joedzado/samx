//! Shared core for samx: input/output helpers, header (@PG) handling and
//! samtools-compatible conventions. Subcommand logic lives in the `samx` crate.

pub mod bamscan;
pub mod cram_md;
mod cram_ref;
pub mod cram_write;
/// The reference repository samx's CRAM readers use (`-T`, then htslib's `M5`/`UR` lookups).
pub use cram_ref::repository_for as cram_repository;
pub mod faidx;
pub mod format;
pub mod header;
pub mod index;
pub mod io;
pub mod pileup;
pub mod pg;
pub mod raw;
pub mod rawbam;
pub mod region;
pub mod samline;
pub mod sort;
pub mod stats;
pub mod threads;

/// Version reported in `@PG VN:` and `--version`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
