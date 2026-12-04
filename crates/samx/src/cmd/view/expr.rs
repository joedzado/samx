//! `samx view -e` filter expressions: a port of htslib's `hts_expr.c` / `sam.c` filter
//! semantics (samtools 1.25 / htslib 1.25). Owned by the `-e` worker.

use noodles::sam::alignment::RecordBuf;
use samx_core::header::Header;

/// A compiled filter expression.
#[derive(Debug)]
pub struct Filter {
    _src: String,
}

/// Error compiling or evaluating an expression (htslib reports these and fails the command).
#[derive(Debug)]
pub struct ExprError(pub String);

impl std::fmt::Display for ExprError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ExprError {}

impl Filter {
    /// Parse an expression (htslib `hts_filter_init`).
    pub fn compile(src: &str) -> Result<Self, ExprError> {
        Err(ExprError(format!(
            "filter expressions are not implemented yet: {src}"
        )))
    }

    /// Evaluate for one record (htslib `sam_passes_filter`): Ok(true) keeps the record.
    pub fn passes(&self, _header: &Header, _record: &RecordBuf) -> Result<bool, ExprError> {
        Ok(true)
    }
}
