//! FASTA/FASTQ records as htslib's `fastq_parse1` turns them into unmapped BAM records
//! (default options: no CASAVA, UMI, aux or SRA-name handling).

use std::io::Read;

use crate::cmd::quickcheck::TextIn;
use crate::cmd::quickcheck::detect::NT16;

/// `BAM_MAX_QNAME_LEN`
const MAX_QNAME: usize = 254;

pub(crate) struct Reader {
    fasta: bool,
    /// `fp->line` after a FASTA record: the next `>` line, empty at EOF; `None` before the
    /// first record.
    line: Option<Vec<u8>>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn isspace(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

impl Reader {
    pub(crate) fn new(fasta: bool) -> Self {
        Self {
            fasta,
            line: None,
            seq: Vec::new(),
            qual: Vec::new(),
        }
    }

    /// The next record as a raw BAM record (the bytes after `block_size`) into `rec`.
    /// `Ok(false)` at EOF, `Err` where htslib returns -2.
    pub(crate) fn next<R: Read>(
        &mut self,
        t: &mut TextIn<R>,
        rec: &mut Vec<u8>,
    ) -> Result<bool, ()> {
        let name_line = match (self.fasta, self.line.take()) {
            (true, Some(l)) => {
                if l.is_empty() {
                    return Ok(false);
                }
                l
            }
            _ => match t.getline()? {
                Some(l) => l,
                None => return Ok(false),
            },
        };
        let prefix = if self.fasta { b'>' } else { b'@' };
        if name_line.first() != Some(&prefix) {
            return Err(());
        }
        let mut name_len = name_line
            .iter()
            .position(|&b| isspace(b))
            .unwrap_or(name_line.len());

        self.seq.clear();
        let sep = if self.fasta { b'>' } else { b'+' };
        loop {
            match t.getline()? {
                None => {
                    if !self.fasta {
                        return Err(());
                    }
                    self.line = Some(Vec::new());
                    break;
                }
                Some(l) if l.first() == Some(&sep) => {
                    if self.fasta {
                        self.line = Some(l);
                    }
                    break;
                }
                Some(l) => self.seq.extend_from_slice(&l),
            }
        }

        let have_qual = !self.fasta;
        if have_qual {
            let mut remainder = self.seq.len();
            self.qual.clear();
            loop {
                let l = t.getline()?.ok_or(())?;
                if l.len() > remainder {
                    return Err(());
                }
                self.qual.extend_from_slice(&l);
                remainder -= l.len();
                if remainder == 0 {
                    break;
                }
            }
            for q in &mut self.qual {
                *q = q.wrapping_sub(b'!');
            }
        }

        let mut flag: u16 = 4;
        if name_len > 2
            && name_line[name_len - 2] == b'/'
            && name_line[name_len - 1].is_ascii_digit()
        {
            flag |= match name_line[name_len - 1] {
                b'1' => 0x40,
                b'2' => 0x80,
                _ => 0xc0,
            } | 0x8
                | 0x1;
            name_len -= 2;
        }
        // `bam_set1`: the name up to `l_qname` bytes (`strncpy` stops at a NUL), `*` if empty.
        let mut qname = &name_line[1..name_len];
        if qname.is_empty() {
            qname = b"*";
        }
        if qname.len() > MAX_QNAME {
            return Err(());
        }
        let l_seq = self.seq.len();
        if l_seq > i32::MAX as usize {
            return Err(());
        }
        let qname_nul = qname.iter().position(|&b| b == 0).unwrap_or(qname.len());

        rec.clear();
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // refID
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // pos
        rec.push((qname.len() + 1) as u8); // l_read_name
        rec.push(0); // mapq
        rec.extend_from_slice(&4680u16.to_le_bytes()); // bin
        rec.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op
        rec.extend_from_slice(&flag.to_le_bytes());
        rec.extend_from_slice(&(l_seq as i32).to_le_bytes());
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next refID
        rec.extend_from_slice(&(-1i32).to_le_bytes()); // next pos
        rec.extend_from_slice(&0i32.to_le_bytes()); // tlen
        rec.extend_from_slice(&qname[..qname_nul]);
        rec.resize(rec.len() + qname.len() - qname_nul + 1, 0);
        for pair in self.seq.chunks(2) {
            let hi = NT16[pair[0] as usize] << 4;
            let lo = pair.get(1).map_or(0, |&b| NT16[b as usize]);
            rec.push(hi | lo);
        }
        if have_qual {
            rec.extend_from_slice(&self.qual);
        } else {
            rec.resize(rec.len() + l_seq, 0xff);
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cmd::quickcheck::detect;
    use crate::cmd::quickcheck::stream::Src;
    use std::io::Write;

    fn records(data: &[u8], fasta: bool) -> Result<Vec<String>, ()> {
        let dir = std::env::temp_dir().join(format!("samx-fastx-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join(if fasta { "t.fa" } else { "t.fq" });
        samx_core::io::create_file(&p)
            .unwrap()
            .write_all(data)
            .unwrap();
        let fmt = detect::detect(data, p.to_str().unwrap()).unwrap();
        let mut t = TextIn::new(&fmt, Src::new(samx_core::io::open_file(&p).unwrap())).unwrap();
        let mut r = Reader::new(fasta);
        let mut rec = Vec::new();
        let mut out = Vec::new();
        let res = loop {
            match r.next(&mut t, &mut rec) {
                Ok(true) => {
                    let mut line = Vec::new();
                    samx_core::raw::sam::format_record::<&[u8]>(&[], &rec, &mut line).unwrap();
                    out.push(String::from_utf8(line).unwrap());
                }
                Ok(false) => break Ok(out),
                Err(()) => break Err(()),
            }
        };
        let _ = std::fs::remove_dir_all(&dir);
        res
    }

    #[test]
    fn fasta_and_fastq() {
        assert_eq!(
            records(b">c1 desc here\nACGTACGTAC\nACG\n>c2\nNNNN\n", true).unwrap(),
            [
                "c1\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTACACG\t*\n",
                "c2\t4\t*\t0\t0\t*\t*\t0\t0\tNNNN\t*\n"
            ]
        );
        assert_eq!(
            records(b"@q1/1 desc\nACGT\n+\nIIII\n@q2/2\nAC\n+q2\n#I\n", false).unwrap(),
            [
                "q1\t77\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
                "q2\t141\t*\t0\t0\t*\t*\t0\t0\tAC\t#I\n"
            ]
        );
        assert!(records(b"@q1\nACGT\n+\nIII\n", false).is_err());
    }
}
