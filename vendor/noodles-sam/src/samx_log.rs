//! samx patch: htslib-style diagnostics for the SAM reader.
//!
//! [`warn`] writes an htslib log line to stderr, or, on a thread that called [`capture`], keeps
//! it until [`take`] so a reader thread's warnings can be printed where the consumer reaches the
//! record (htslib parses on the consumer's thread). [`strprint`] is htslib's `hts_strprint`.

use std::cell::RefCell;
use std::io::Write;

thread_local! {
    static CAPTURED: RefCell<Option<Vec<u8>>> = const { RefCell::new(None) };
}

/// Keep this thread's log lines (until [`take`]) instead of writing them.
pub fn capture() {
    CAPTURED.with(|c| *c.borrow_mut() = Some(Vec::new()));
}

/// The log lines kept since the last call (empty when not capturing).
pub fn take() -> Vec<u8> {
    CAPTURED.with(|c| c.borrow_mut().as_mut().map(std::mem::take).unwrap_or_default())
}

/// Write `line` (without its newline) as a log line.
pub fn log(line: &[u8]) {
    let kept = CAPTURED.with(|c| match c.borrow_mut().as_mut() {
        Some(buf) => {
            buf.extend_from_slice(line);
            buf.push(b'\n');
            true
        }
        None => false,
    });
    if !kept {
        let mut e = std::io::stderr().lock();
        let _ = e.write_all(line);
        let _ = e.write_all(b"\n");
    }
}

/// htslib's `hts_strprint(buf, buflen, quote, s, SIZE_MAX)`: `s` quoted, with `\n` `\r` `\t`
/// `\0` `\\` and the quote backslash-escaped, other unprintable bytes as `\xHH`, cut to fit
/// `buflen` bytes (with its NUL) and then ended `..."`/`...`.
pub fn strprint(buflen: usize, quote: Option<u8>, s: &[u8]) -> Vec<u8> {
    let qlen = usize::from(quote.is_some());
    let mut t: Vec<u8> = Vec::with_capacity(s.len() + 2);
    if let Some(q) = quote {
        t.push(q);
    }
    for &b in s {
        let (c, clen) = match b {
            b'\n' => (b'n', 2),
            b'\r' => (b'r', 2),
            b'\t' => (b't', 2),
            0 => (b'0', 2),
            b'\\' => (b'\\', 2),
            _ if Some(b) == quote => (b, 2),
            _ if (0x20..0x7f).contains(&b) => (b, 1),
            _ => (b, 4),
        };
        if t.len() + clen + qlen >= buflen {
            while t.len() + 3 + qlen >= buflen {
                t.pop();
            }
            if let Some(q) = quote {
                t.push(q);
            }
            t.extend_from_slice(b"...");
            return t;
        }
        match clen {
            4 => t.extend_from_slice(format!("\\x{c:02X}").as_bytes()),
            2 => t.extend_from_slice(&[b'\\', c]),
            _ => t.push(c),
        }
    }
    if let Some(q) = quote {
        t.push(q);
    }
    t
}
