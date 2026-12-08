use std::io;

use bstr::BStr;

use crate::record::codec::encoder::num::write_u8;

// § 4.2.4 " Auxiliary data encoding" (2024-11-06): "String fields ... are represented as
// `NUL`-terminated text strings..."
pub(super) fn write_string(dst: &mut Vec<u8>, s: &BStr) -> io::Result<()> {
    const NUL: u8 = 0x00;

    if is_valid(s) {
        dst.extend(s.iter());
        write_u8(dst, NUL);
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid string",
        ))
    }
}

// samx patch: htslib writes a `Z` value of any bytes (the spec's "`[ !-~]*`" is not checked).
fn is_valid(_: &BStr) -> bool {
    true
}

#[cfg(test)]
mod tests {
    use bstr::BStr;

    use super::*;

    #[test]
    fn test_write_string() -> io::Result<()> {
        let mut buf = Vec::new();

        buf.clear();
        write_string(&mut buf, BStr::new(b"ndls"))?;
        assert_eq!(buf, [b'n', b'd', b'l', b's', 0x00]);

        // samx patch: any bytes, as htslib.
        buf.clear();
        write_string(&mut buf, BStr::new("🍜"))?;
        assert_eq!(buf, [0xf0, 0x9f, 0x8d, 0x9c, 0x00]);

        Ok(())
    }

    #[test]
    fn test_is_valid() {
        assert!(is_valid(BStr::new(b"")));
        assert!(is_valid(BStr::new(b"ndls")));
        assert!(is_valid(BStr::new(b" ")));
        assert!(is_valid(BStr::new("🍜")));
    }
}
