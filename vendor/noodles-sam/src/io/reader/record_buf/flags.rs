//! SAM record buf flags reader.

use std::{error, fmt};

use crate::alignment::record::Flags;

/// An error when raw SAM record flags fail to parse.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ParseError {
    /// The input is invalid.
    Invalid(lexical_core::Error),
}

impl error::Error for ParseError {
    fn source(&self) -> Option<&(dyn error::Error + 'static)> {
        match self {
            Self::Invalid(e) => Some(e),
        }
    }
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(_) => write!(f, "invalid input"),
        }
    }
}

pub(crate) fn parse_flags(src: &[u8]) -> Result<Flags, ParseError> {
    // samx patch: read FLAG as htslib's `parse_sam_flag` does. An empty field is 0, and from a
    // leading `0` it is `strtoul(v, &end, 0)`: octal (`073` is 59), or hex after `0x`/`0X`.
    let radix_digits = |d: &[u8], radix: u32, at: usize| -> Result<u16, ParseError> {
        let mut v: u32 = 0;
        for (i, &c) in d.iter().enumerate() {
            let x = (c as char)
                .to_digit(radix)
                .ok_or(ParseError::Invalid(lexical_core::Error::InvalidDigit(at + i)))?;
            v = v * radix + x;
            if v > u32::from(u16::MAX) {
                return Err(ParseError::Invalid(lexical_core::Error::Overflow(at + i)));
            }
        }
        Ok(v as u16)
    };
    let n = match src {
        [] | [b'0'] => 0,
        [b'0', b'x' | b'X', d @ ..] if !d.is_empty() => radix_digits(d, 16, 2)?,
        [b'0', d @ ..] => radix_digits(d, 8, 1)?,
        _ => lexical_core::parse::<u16>(src).map_err(ParseError::Invalid)?,
    };
    Ok(Flags::from(n))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_flags() {
        assert_eq!(parse_flags(b"0"), Ok(Flags::empty()));
        assert_eq!(parse_flags(b"4"), Ok(Flags::UNMAPPED));

        assert_eq!(parse_flags(b""), Ok(Flags::empty()));
        assert_eq!(parse_flags(b"073"), Ok(Flags::from(59)));
        assert_eq!(parse_flags(b"0xA3"), Ok(Flags::from(0xa3)));
        assert!(matches!(parse_flags(b"09"), Err(ParseError::Invalid(_))));
        assert!(matches!(parse_flags(b"-4"), Err(ParseError::Invalid(_))));
        assert!(matches!(parse_flags(b"n"), Err(ParseError::Invalid(_))));
    }
}
