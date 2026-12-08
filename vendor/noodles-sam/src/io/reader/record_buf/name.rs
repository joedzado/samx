//! SAM record buf name reader.

use std::{error, fmt};

use bstr::BString;

/// An error when a raw SAM record name fails to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ParseError {
    /// The input is empty.
    Empty,
}

impl error::Error for ParseError {}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Empty => write!(f, "empty input"),
        }
    }
}

pub(super) fn parse_name(src: &[u8], name: &mut Option<BString>) -> Result<(), ParseError> {
    // samx patch: htslib `sam_parse1` reads an empty name (with a warning), and names of any
    // bytes but a tab (`[W::sam_parse1] empty query name`).
    if src.is_empty() {
        eprintln!("[W::sam_parse1] empty query name");
    }

    if let Some(name) = name {
        name.clear();
        name.extend(src);
    } else {
        *name = Some(BString::from(src));
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_name() -> Result<(), ParseError> {
        let mut name = None;

        parse_name(b"r0", &mut name)?;
        assert_eq!(name, Some(BString::from(b"r0")));

        parse_name(b"", &mut name)?;
        assert_eq!(name, Some(BString::from(b"")));

        Ok(())
    }
}
