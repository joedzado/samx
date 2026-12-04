//! Shared core for samx: input/output helpers, header (@PG) handling and
//! samtools-compatible conventions. Subcommand logic lives in the `samx` crate.

pub mod header;
pub mod io;
pub mod pg;

/// Version reported in `@PG VN:` and `--version`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
