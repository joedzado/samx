//! samx patch: htslib-style diagnostics for the SAM reader.
//!
//! [`warn`] writes an htslib log line to stderr, or, on a thread that called [`capture`], keeps
//! it until [`take`] so a reader thread's warnings can be printed where the consumer reaches the
//! record (htslib parses on the consumer's thread). [`strprint`] is htslib's `hts_strprint`.

use std::cell::RefCell;
use std::io::Write;

thread_local! {
    static CAPTURED: RefCell<Option<Vec<u8>>> = const { RefCell::new(None) };
    static MUTED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// Run `f` with this thread's log lines dropped: for a second parse of a line whose warnings
/// were already written.
pub fn muted<T>(f: impl FnOnce() -> T) -> T {
    let was = MUTED.with(|m| m.replace(true));
    let r = f();
    MUTED.with(|m| m.set(was));
    r
}

/// htslib's `hts_verbose` (3, warnings, by default): the one log level of every htslib line samx
/// prints (`samx_core::hts_log` and the CRAM reader's log read it too).
static VERBOSITY: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(3);

/// Set htslib's `hts_verbose`: `[E::` lines need 1, `[W::` lines 3, `[M::` / `[I::` lines 4.
pub fn set_verbosity(v: i32) {
    VERBOSITY.store(v, std::sync::atomic::Ordering::Relaxed);
}

/// `hts_log`'s test for a message of `severity` (1 error, 3 warning, 4 info): the level converts
/// to unsigned, so a negative one shows everything.
pub fn level_enabled(severity: u32) -> bool {
    severity <= VERBOSITY.load(std::sync::atomic::Ordering::Relaxed) as u32
}

/// Whether the log line `line` shows at the current level (by its `[E::` / `[W::` / `[M::` /
/// `[I::` prefix; other lines always do).
pub fn line_enabled(line: &[u8]) -> bool {
    let need = match line.get(..4) {
        Some(b"[E::") => 1,
        Some(b"[W::") => 3,
        Some(b"[M::" | b"[I::") => 4,
        _ => return true,
    };
    level_enabled(need)
}

/// Keep this thread's log lines (until [`take`]) instead of writing them.
pub fn capture() {
    CAPTURED.with(|c| *c.borrow_mut() = Some(Vec::new()));
}

/// The log lines kept since the last call (empty when not capturing).
pub fn take() -> Vec<u8> {
    CAPTURED.with(|c| c.borrow_mut().as_mut().map(std::mem::take).unwrap_or_default())
}

/// Whether this thread holds log lines kept since the last [`take`] (cheap enough to ask per
/// record).
pub fn pending() -> bool {
    CAPTURED.with(|c| c.borrow().as_ref().is_some_and(|b| !b.is_empty()))
}

/// Write `line` (without its newline) as a log line.
pub fn log(line: &[u8]) {
    if !line_enabled(line) || MUTED.with(|m| m.get()) {
        return;
    }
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

/// The error a SAM record read gives once htslib's log lines for the failure are written
/// ([`parse_failed`]): commands print only their own message after it, as samtools does.
#[derive(Debug)]
pub struct Reported;

impl std::fmt::Display for Reported {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("SAM record parse error")
    }
}

impl std::error::Error for Reported {}

/// Whether `e` is a failed SAM record parse whose log lines are written ([`Reported`], or the
/// reader's parse error before [`parse_failed`] saw it).
pub fn is_reported(e: &std::io::Error) -> bool {
    e.get_ref()
        .is_some_and(|x| x.is::<Reported>() || x.is::<ParseError>())
}

/// htslib's `sam_read1_sam` after `sam_parse1` failed on line `lineno` (header lines count;
/// `None` where htslib parses without the warning: the first line of a headerless file, read
/// with the header, or a multi-threaded or indexed read): `[W::sam_read1_sam] Parse error at
/// line N`, and [`Reported`]. Other errors come back unchanged.
pub fn parse_failed(e: std::io::Error, lineno: Option<u64>) -> std::io::Error {
    if !e.get_ref().is_some_and(|x| x.is::<ParseError>()) {
        return e;
    }
    if let Some(n) = lineno {
        log(format!("[W::sam_read1_sam] Parse error at line {n}").as_bytes());
    }
    std::io::Error::new(std::io::ErrorKind::InvalidData, Reported)
}

/// [`parse_failed`] for `sam_read1_sam` reading the `n`th line of a file whose header was read
/// first (line 1 is then a headerless file's first line, which comes without the warning).
pub fn read1_failed(e: std::io::Error, n: u64) -> std::io::Error {
    parse_failed(e, (n != 1).then_some(n))
}

use crate::io::reader::record_buf::ParseError;
