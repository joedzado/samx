//! htslib's `kseq_read` (kseq.h): the FASTA/FASTQ reader `samtools dict` uses.

use std::io::BufRead;

pub struct Kseq<R> {
    r: R,
    /// The header character already read (`>` or `@`), 0 when the next header must be searched.
    last_char: u8,
    pub name: Vec<u8>,
    pub comment: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

/// Why `kseq_read` stopped short of a record (`-2` truncated quality, `-3` read error).
#[derive(Debug)]
pub struct KseqError;

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

impl<R: BufRead> Kseq<R> {
    pub fn new(r: R) -> Self {
        Self {
            r,
            last_char: 0,
            name: Vec::new(),
            comment: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
        }
    }

    fn getc(&mut self) -> Result<Option<u8>, KseqError> {
        let buf = self.r.fill_buf().map_err(|_| KseqError)?;
        let Some(&c) = buf.first() else {
            return Ok(None);
        };
        self.r.consume(1);
        Ok(Some(c))
    }

    /// `ks_getuntil2` into `which` (0 name, 1 comment, 2 seq, 3 qual). `space` splits at
    /// whitespace (`KS_SEP_SPACE`), else at `\n` (`KS_SEP_LINE`, which drops a `\r` before it when
    /// the string is longer than one byte). Returns `None` when nothing was read at EOF, else the
    /// delimiter found (0 at EOF).
    fn getuntil(&mut self, which: u8, space: bool, append: bool) -> Result<Option<u8>, KseqError> {
        let mut s = std::mem::take(match which {
            0 => &mut self.name,
            1 => &mut self.comment,
            2 => &mut self.seq,
            _ => &mut self.qual,
        });
        if !append {
            s.clear();
        }
        let mut gotany = false;
        let mut dret = 0u8;
        loop {
            let buf = match self.r.fill_buf() {
                Ok(b) => b,
                Err(_) => return Err(KseqError),
            };
            if buf.is_empty() {
                break;
            }
            let pos = if space {
                buf.iter().position(|&b| is_space(b))
            } else {
                memchr::memchr(b'\n', buf)
            };
            gotany = true;
            match pos {
                Some(i) => {
                    s.extend_from_slice(&buf[..i]);
                    dret = buf[i];
                    self.r.consume(i + 1);
                    break;
                }
                None => {
                    let n = buf.len();
                    s.extend_from_slice(buf);
                    self.r.consume(n);
                }
            }
        }
        let ret = if !gotany {
            None
        } else {
            if !space && s.len() > 1 && s.last() == Some(&b'\r') {
                s.pop();
            }
            Some(dret)
        };
        *match which {
            0 => &mut self.name,
            1 => &mut self.comment,
            2 => &mut self.seq,
            _ => &mut self.qual,
        } = s;
        Ok(ret)
    }

    /// The next record: `Ok(None)` at EOF, `Err` for a truncated quality string or a read error.
    pub fn read(&mut self) -> Result<Option<usize>, KseqError> {
        if self.last_char == 0 {
            loop {
                match self.getc()? {
                    None => return Ok(None),
                    Some(c @ (b'>' | b'@')) => {
                        self.last_char = c;
                        break;
                    }
                    Some(_) => {}
                }
            }
        }
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        let Some(c) = self.getuntil(0, true, false)? else {
            return Ok(None);
        };
        if c != b'\n' {
            self.getuntil(1, false, false)?;
        }
        let mut c;
        loop {
            c = self.getc()?;
            match c {
                None | Some(b'>' | b'+' | b'@') => break,
                Some(b'\n') => {}
                Some(b) => {
                    self.seq.push(b);
                    self.getuntil(2, false, true)?;
                }
            }
        }
        if let Some(h @ (b'>' | b'@')) = c {
            self.last_char = h;
        }
        if c != Some(b'+') {
            return Ok(Some(self.seq.len()));
        }
        loop {
            match self.getc()? {
                None => return Err(KseqError),
                Some(b'\n') => break,
                Some(_) => {}
            }
        }
        while self.getuntil(3, false, true)?.is_some() && self.qual.len() < self.seq.len() {}
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return Err(KseqError);
        }
        Ok(Some(self.seq.len()))
    }
}
