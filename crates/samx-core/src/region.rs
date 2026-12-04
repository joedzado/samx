//! Regions and indexed random access (owned by the lead).
//!
//! Region strings follow htslib `hts_parse_region` (`chr`, `chr:beg-end`, `chr:beg`, `chr:beg-`,
//! commas in numbers, `{name}` for names containing `:`, `*` = unmapped, `.` = everything).

use std::io;

use noodles::sam::alignment::RecordBuf;

use crate::header::Header;
use crate::io::ReaderOptions;

/// A parsed region. Coordinates are 1-based inclusive like the region syntax.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Region {
    /// `.`: every record.
    All,
    /// `*`: unplaced unmapped records.
    Unmapped,
    /// A reference interval; `end == None` means to the end of the reference.
    Ref {
        name: Vec<u8>,
        start: u64,
        end: Option<u64>,
    },
}

/// Why a region string could not be used.
#[derive(Debug)]
pub enum RegionError {
    /// Syntax error or unknown reference name (htslib warns and continues for these).
    Invalid(String),
}

impl std::fmt::Display for RegionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RegionError::Invalid(s) => write!(f, "invalid region \"{s}\""),
        }
    }
}

/// Parse a region against the header's reference names.
pub fn parse(s: &str, _header: &Header) -> Result<Region, RegionError> {
    Err(RegionError::Invalid(s.to_string()))
}

/// Indexed reader for BAM (BAI/CSI), CRAM (CRAI) and BGZF SAM (CSI/BAI).
pub struct IndexedReader {
    _private: (),
}

impl IndexedReader {
    /// Open `path` with its index (`index` overrides the default `<path>.bai`/`.csi`/`.crai`
    /// lookup, for `-X`). Fails with htslib's message if the input cannot be indexed or has
    /// no index: "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files."
    pub fn open(_path: &str, _index: Option<&str>, _opts: &ReaderOptions) -> io::Result<Self> {
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.",
        ))
    }

    pub fn read_header(&mut self) -> io::Result<Header> {
        unimplemented!("region queries land with the core region work")
    }

    /// Visit records overlapping `region` in file order (one region, like `sam_itr_querys`).
    pub fn query<F>(&mut self, _header: &Header, _region: &Region, _f: F) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        unimplemented!("region queries land with the core region work")
    }

    /// `-M` semantics (`sam_itr_regarray`): regions merged, each record visited once, in
    /// coordinate order.
    pub fn query_multi<F>(&mut self, _header: &Header, _regions: &[Region], _f: F) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        unimplemented!("region queries land with the core region work")
    }
}
