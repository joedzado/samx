//! The FASTQ/FASTA output files of `bam2fq`: htslib `sam_open_z` + `sam_write1` +
//! `sam_close`.
//!
//! Plain outputs go through an `hFILE`. samx keeps larger buffers, but tracks where htslib's
//! buffer would have handed data to the OS ([`HFileEmu`]): when the command fails part-way
//! (without closing its outputs, as samtools does) exactly that prefix reaches the file, and two
//! handles on the same stdout interleave as they do in samtools. Names ending `.gz`, `.bgz` or
//! `.bgzf` are written as BGZF (compressed on worker threads with `-@`), which decodes to the
//! same text.

use std::fs::{File, OpenOptions};
use std::io::{self, Write};

use samx_core::sort::BgzfWriter;

/// When samx's own buffer for a plain output is flushed (htslib's hand-off points are tracked
/// separately).
const FLUSH_AT: usize = 1 << 20;

/// htslib's `hFILE` write buffering (`hwrite` / `hwrite2`): how many of the bytes written so
/// far are still in its buffer.
#[derive(Clone, Copy, Debug)]
pub struct HFileEmu {
    cap: usize,
    fill: usize,
}

impl HFileEmu {
    pub fn new(cap: usize) -> Self {
        Self {
            cap: cap.max(1),
            fill: 0,
        }
    }

    /// `hwrite(fp, data, len)`; afterwards `fill` bytes are buffered.
    #[inline]
    pub fn write(&mut self, len: usize) {
        let room = self.cap - self.fill;
        if len <= room {
            self.fill += len;
        } else {
            // Fill the buffer, flush it, then write large remainders straight through.
            let rest = len - room;
            self.fill = if rest * 2 >= self.cap { 0 } else { rest };
        }
    }

    pub fn buffered(&self) -> usize {
        self.fill
    }
}

/// htslib `blksize()`: the hFILE buffer size for a newly opened descriptor (`st_blksize`, 128 KiB
/// for pipes and when unknown).
fn blksize(f: &File) -> usize {
    #[cfg(unix)]
    {
        use std::os::unix::fs::{FileTypeExt, MetadataExt};
        match f.metadata() {
            Ok(m) if m.file_type().is_fifo() => 128 * 1024,
            Ok(m) if m.blksize() > 0 => m.blksize() as usize,
            _ => 128 * 1024,
        }
    }
    #[cfg(not(unix))]
    {
        let _ = f;
        128 * 1024
    }
}

#[cfg(unix)]
fn stdout_file() -> std::mem::ManuallyDrop<File> {
    use std::os::unix::io::FromRawFd;
    // SAFETY: fd 1 stays open for the whole process; ManuallyDrop never closes it.
    std::mem::ManuallyDrop::new(unsafe { File::from_raw_fd(1) })
}

fn stdout_blksize() -> usize {
    #[cfg(unix)]
    {
        blksize(&stdout_file())
    }
    #[cfg(not(unix))]
    {
        128 * 1024
    }
}

/// A plain-text output.
pub struct Plain {
    w: Box<dyn Write + Send>,
    /// Bytes not yet handed to `w`.
    buf: Vec<u8>,
    emu: HFileEmu,
    /// Write to `w` exactly when htslib would (another handle shares the descriptor).
    exact: bool,
    is_stdout: bool,
}

impl Plain {
    fn handed_off(&self) -> usize {
        self.buf.len() - self.emu.buffered()
    }

    fn push_out(&mut self, n: usize) -> io::Result<()> {
        if n > 0 {
            self.w.write_all(&self.buf[..n])?;
            self.buf.drain(..n);
        }
        Ok(())
    }

    /// Account for `len` bytes just appended to `buf` as one `hwrite`.
    #[inline]
    fn wrote(&mut self, len: usize) -> io::Result<()> {
        self.emu.write(len);
        if self.exact {
            let n = self.handed_off();
            if n > 0 {
                self.push_out(n)?;
                self.w.flush()?;
            }
        } else if self.buf.len() >= FLUSH_AT {
            let n = self.handed_off();
            self.push_out(n)?;
        }
        Ok(())
    }
}

/// A BGZF output.
pub struct Bgzf {
    w: Option<Box<BgzfWriter>>,
    line: Vec<u8>,
}

pub enum Kind {
    Plain(Plain),
    Bgzf(Bgzf),
}

/// One opened output file (several of `-0/-1/-2/-s/--i1/--i2` may share it).
pub struct Out {
    pub kind: Kind,
}

/// How to open outputs.
pub struct OpenCfg {
    /// `-c` (0..=9).
    pub level: i32,
    /// BGZF compression threads (> 1 compresses on workers).
    pub threads: usize,
}

/// `sam_open_z`'s test for a BGZF name.
pub fn is_bgzf_name(name: &str) -> bool {
    let b = name.as_bytes();
    let l = b.len();
    (l > 3 && name.ends_with(".gz"))
        || (l > 4 && name.ends_with(".bgz"))
        || (l > 5 && name.ends_with(".bgzf"))
}

impl Out {
    /// `sam_open_z(name, "wf"/"wF")`: `-` is stdout.
    pub fn open(name: &str, cfg: &OpenCfg) -> io::Result<Self> {
        let (w, cap, is_stdout): (Box<dyn Write + Send>, usize, bool) = if name == "-" {
            (Box::new(io::stdout()), stdout_blksize(), true)
        } else {
            let f = OpenOptions::new()
                .write(true)
                .create(true)
                .truncate(true)
                .open(name)?;
            if f.metadata().is_ok_and(|m| m.is_dir()) {
                return Err(samx_core::hts_log::os_error(21));
            }
            let cap = blksize(&f);
            (Box::new(f), cap, false)
        };
        let kind = if is_bgzf_name(name) {
            Kind::Bgzf(Bgzf {
                w: Some(Box::new(BgzfWriter::new(w, cfg.level, cfg.threads))),
                line: Vec::new(),
            })
        } else {
            Kind::Plain(Plain {
                w,
                buf: Vec::with_capacity(FLUSH_AT + (1 << 16)),
                emu: HFileEmu::new(cap),
                exact: false,
                is_stdout,
            })
        };
        Ok(Self { kind })
    }

    /// An output that discards everything (fuzzing).
    pub fn sink(bgzf: bool, level: i32) -> Self {
        let w: Box<dyn Write + Send> = Box::new(io::sink());
        let kind = if bgzf {
            Kind::Bgzf(Bgzf {
                w: Some(Box::new(BgzfWriter::new(w, level, 1))),
                line: Vec::new(),
            })
        } else {
            Kind::Plain(Plain {
                w,
                buf: Vec::new(),
                emu: HFileEmu::new(4096),
                exact: false,
                is_stdout: false,
            })
        };
        Self { kind }
    }

    pub fn is_stdout(&self) -> bool {
        matches!(&self.kind, Kind::Plain(p) if p.is_stdout)
    }

    /// Hand data to the OS exactly when htslib does (for handles sharing stdout).
    pub fn set_exact(&mut self) {
        if let Kind::Plain(p) = &mut self.kind {
            p.exact = true;
        }
    }

    /// Format one record with `f` (which appends the text, or fails leaving partial output) and
    /// write it as `sam_write1` does.
    #[inline]
    pub fn write_with<E>(
        &mut self,
        f: impl FnOnce(&mut Vec<u8>) -> Result<(), E>,
    ) -> Result<(), WriteErr<E>> {
        match &mut self.kind {
            Kind::Plain(p) => {
                let start = p.buf.len();
                if let Err(e) = f(&mut p.buf) {
                    p.buf.truncate(start);
                    return Err(WriteErr::Format(e));
                }
                let len = p.buf.len() - start;
                p.wrote(len).map_err(WriteErr::Io)
            }
            Kind::Bgzf(b) => {
                b.line.clear();
                f(&mut b.line).map_err(WriteErr::Format)?;
                let w =
                    b.w.as_mut()
                        .ok_or_else(|| WriteErr::Io(io::Error::other("closed")))?;
                w.flush_try(b.line.len()).map_err(WriteErr::Io)?;
                w.write(&b.line).map_err(WriteErr::Io)
            }
        }
    }

    /// `hts_flush` (what samtools' `print_error` does to its stdout file).
    pub fn flush_all(&mut self) -> io::Result<()> {
        if let Kind::Plain(p) = &mut self.kind {
            let n = p.buf.len();
            p.push_out(n)?;
            p.emu = HFileEmu::new(p.emu.cap);
            p.w.flush()?;
        }
        Ok(())
    }

    /// `sam_close`.
    pub fn close(&mut self) -> io::Result<()> {
        match &mut self.kind {
            Kind::Plain(p) => {
                let n = p.buf.len();
                p.push_out(n)?;
                p.w.flush()
            }
            Kind::Bgzf(b) => match b.w.take() {
                Some(w) => w.finish().map(|_| ()),
                None => Ok(()),
            },
        }
    }

    /// The process is exiting without closing this output: only what htslib had already
    /// handed to the OS stays.
    pub fn abandon(&mut self) {
        if let Kind::Plain(p) = &mut self.kind {
            let n = p.handed_off();
            let _ = p.push_out(n);
            let _ = p.w.flush();
        }
    }
}

pub enum WriteErr<E> {
    Format(E),
    Io(io::Error),
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hfile_buffering() {
        let mut e = HFileEmu::new(100);
        e.write(60);
        assert_eq!(e.buffered(), 60);
        e.write(30);
        assert_eq!(e.buffered(), 90);
        // 10 fit, the buffer is flushed, 20 stay buffered.
        e.write(30);
        assert_eq!(e.buffered(), 20);
        // 80 fit, flush, 70 left: 70*2 >= 100 goes straight out.
        e.write(150);
        assert_eq!(e.buffered(), 0);
    }

    #[test]
    fn bgzf_names() {
        assert!(is_bgzf_name("a.gz"));
        assert!(!is_bgzf_name(".gz"));
        assert!(is_bgzf_name("x.bgz"));
        assert!(is_bgzf_name("x.bgzf"));
        assert!(!is_bgzf_name(".bgzf"));
        assert!(!is_bgzf_name("x.fq"));
    }
}
