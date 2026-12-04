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

    /// Raw DEFLATE decompression into `out`; returns the decompressed length, or `None` when
    /// the data is invalid or does not fit.
    pub fn deflate_decompress(&mut self, input: &[u8], out: &mut [u8]) -> Option<usize> {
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
        (r == sys::libdeflate_result_LIBDEFLATE_SUCCESS).then_some(actual)
    }
}

impl Drop for Decompressor {
    fn drop(&mut self) {
        // SAFETY: allocated by libdeflate_alloc_decompressor and freed once.
        unsafe { sys::libdeflate_free_decompressor(self.0) }
    }
}

pub struct Compressor(*mut sys::libdeflate_compressor);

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

pub fn crc32(data: &[u8]) -> u32 {
    // SAFETY: pointer and length describe a live slice.
    unsafe { sys::libdeflate_crc32(0, data.as_ptr() as *const _, data.len()) }
}
