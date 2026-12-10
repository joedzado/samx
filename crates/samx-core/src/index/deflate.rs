//! Safe wrappers around libdeflate 1.14 (`libdeflate-sys` 0.11.0 bundles exactly that version).
//!
//! The reference samtools 1.25 is built against Debian bookworm's libdeflate 1.14, and htslib
//! compresses BGZF blocks with it. CSI index files are BGZF, so producing them byte-for-byte
//! needs the same compressor at the same level; other DEFLATE encoders (zlib, zlib-rs, miniz,
//! newer libdeflate) emit different, equally valid, streams.

use std::os::raw::c_int;

use libdeflate_sys as sys;

pub struct Decompressor(*mut sys::libdeflate_decompressor);

impl Decompressor {
    pub fn new() -> Self {
        // SAFETY: plain allocation; null is checked.
        let p = unsafe { sys::libdeflate_alloc_decompressor() };
        assert!(!p.is_null(), "libdeflate_alloc_decompressor failed");
        Self(p)
    }

    /// Raw DEFLATE decompression into `out`; returns the decompressed length, or libdeflate's
    /// result code on failure (1 bad data, 2 short output, 3 insufficient space), which htslib
    /// logs.
    pub fn deflate_decompress(&mut self, input: &[u8], out: &mut [u8]) -> Result<usize, i32> {
        let mut actual = 0usize;
        // SAFETY: the pointers and lengths describe live slices; libdeflate writes at most
        // `out.len()` bytes and `actual`.
        let r = unsafe {
            sys::libdeflate_deflate_decompress(
                self.0,
                input.as_ptr() as *const _,
                input.len(),
                out.as_mut_ptr() as *mut _,
                out.len(),
                &mut actual,
            )
        };
        if r == sys::libdeflate_result_LIBDEFLATE_SUCCESS {
            Ok(actual)
        } else {
            Err(r as i32)
        }
    }
}

unsafe extern "C" {
    // In libdeflate 1.14 (bundled by libdeflate-sys 0.11.0), which does not bind it.
    fn libdeflate_gzip_decompress_ex(
        decompressor: *mut sys::libdeflate_decompressor,
        in_: *const std::os::raw::c_void,
        in_nbytes: usize,
        out: *mut std::os::raw::c_void,
        out_nbytes_avail: usize,
        actual_in_nbytes_ret: *mut usize,
        actual_out_nbytes_ret: *mut usize,
    ) -> sys::libdeflate_result;
}

/// `data` as exactly one gzip member (nothing after it), sized by its ISIZE trailer; `None`
/// otherwise (callers fall back to a streaming decoder).
pub fn gunzip_whole(data: &[u8]) -> Option<Vec<u8>> {
    let isize = u32::from_le_bytes(data.get(data.len().checked_sub(4)?..)?.try_into().ok()?);
    // ISIZE is the length mod 2^32; DEFLATE expands at most ~1032x.
    let len = isize as usize;
    if len > data.len().saturating_mul(1032) {
        return None;
    }
    let mut out = vec![0u8; len];
    let d = Decompressor::new();
    let (mut used_in, mut used_out) = (0usize, 0usize);
    // SAFETY: the pointers and lengths describe live slices; libdeflate writes at most
    // `out.len()` bytes and the two counts.
    let r = unsafe {
        libdeflate_gzip_decompress_ex(
            d.0,
            data.as_ptr() as *const _,
            data.len(),
            out.as_mut_ptr() as *mut _,
            out.len(),
            &mut used_in,
            &mut used_out,
        )
    };
    (r == sys::libdeflate_result_LIBDEFLATE_SUCCESS && used_in == data.len() && used_out == len)
        .then_some(out)
}

impl Drop for Decompressor {
    fn drop(&mut self) {
        // SAFETY: allocated by libdeflate_alloc_decompressor and freed once.
        unsafe { sys::libdeflate_free_decompressor(self.0) }
    }
}

pub struct Compressor(*mut sys::libdeflate_compressor);

// SAFETY: a libdeflate compressor has no thread affinity; it is owned exclusively and only used
// through `&mut self`, so moving it to another thread is sound.
unsafe impl Send for Compressor {}

impl Compressor {
    pub fn new(level: i32) -> Self {
        // SAFETY: plain allocation; null is checked.
        let p = unsafe { sys::libdeflate_alloc_compressor(level as c_int) };
        assert!(!p.is_null(), "libdeflate_alloc_compressor failed");
        Self(p)
    }

    /// Raw DEFLATE compression into `out`; `None` when it does not fit.
    pub fn deflate_compress(&mut self, input: &[u8], out: &mut [u8]) -> Option<usize> {
        // SAFETY: the pointers and lengths describe live slices.
        let n = unsafe {
            sys::libdeflate_deflate_compress(
                self.0,
                input.as_ptr() as *const _,
                input.len(),
                out.as_mut_ptr() as *mut _,
                out.len(),
            )
        };
        (n > 0).then_some(n)
    }
}

impl Drop for Compressor {
    fn drop(&mut self) {
        // SAFETY: allocated by libdeflate_alloc_compressor and freed once.
        unsafe { sys::libdeflate_free_compressor(self.0) }
    }
}

/// CRC-32 (the gzip/BGZF one). crc32fast, not `libdeflate_crc32`: libdeflate-sys builds
/// libdeflate without its PCLMUL path, which made the CRC about 4x slower than crc32fast's
/// (a third of a level-0 BAM write). The values are the same.
pub fn crc32(data: &[u8]) -> u32 {
    crc32fast::hash(data)
}
