//! samx patch: htslib-style diagnostics for CRAM decoding.
//!
//! [`log`] writes an htslib log line to stderr, or, on a thread that called [`capture`], keeps
//! it until [`take`], so lines logged while a container is decoded on a worker thread can be
//! printed where the consumer reaches that container (htslib decodes in file order).
//! [`set_errno`] records the error of the last failed reference lookup, which htslib leaves in
//! `errno` for the caller's message ([`reference_error`]).

use std::cell::{Cell, RefCell};
use std::io::{self, Write};

thread_local! {
    static CAPTURED: RefCell<Option<Vec<u8>>> = const { RefCell::new(None) };
    static ERRNO: Cell<i32> = const { Cell::new(0) };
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
    if !noodles_sam::samx_log::line_enabled(line) {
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
        let mut e = io::stderr().lock();
        let _ = e.write_all(line);
        let _ = e.write_all(b"\n");
    }
}

/// Record `errno` of a failed reference lookup on this thread.
pub fn set_errno(errno: i32) {
    ERRNO.with(|e| e.set(errno));
}

/// A decode failure whose htslib messages have been logged already; it shows as the `errno`
/// htslib leaves (C's `strerror` text).
#[derive(Debug)]
pub struct Logged(io::Error);

impl std::fmt::Display for Logged {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = self.0.to_string();
        f.write_str(s.rfind(" (os error ").map_or(&s[..], |p| &s[..p]))
    }
}

impl std::error::Error for Logged {}

/// The error a reference that could not be loaded leaves: the last failed lookup's (`ENOENT`
/// when there was none).
pub fn reference_error() -> io::Error {
    const ENOENT: i32 = 2;
    let errno = ERRNO.with(Cell::get);
    let e = os_error(if errno == 0 { ENOENT } else { errno });
    io::Error::new(e.kind(), Logged(e))
}

/// An error for (Linux) `errno`. On Windows a raw OS error is a Win32 code, so it carries glibc's
/// text for the errno values reference lookups leave instead.
fn os_error(errno: i32) -> io::Error {
    #[cfg(not(windows))]
    {
        io::Error::from_raw_os_error(errno)
    }
    #[cfg(windows)]
    {
        let (kind, text) = match errno {
            2 => (io::ErrorKind::NotFound, "No such file or directory"),
            13 => (io::ErrorKind::PermissionDenied, "Permission denied"),
            20 => (io::ErrorKind::Other, "Not a directory"),
            21 => (io::ErrorKind::Other, "Is a directory"),
            22 => (io::ErrorKind::InvalidInput, "Invalid argument"),
            _ => return io::Error::other(format!("Unknown error {errno}")),
        };
        io::Error::new(kind, text)
    }
}

/// Whether `e`'s messages have been logged already (callers then add only their own).
pub fn is_logged(e: &io::Error) -> bool {
    e.get_ref().is_some_and(|x| x.is::<Logged>())
}
