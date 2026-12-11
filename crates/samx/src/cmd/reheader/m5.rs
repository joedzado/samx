//! The "Fix M5 strings" step of htslib's `cram_write_SAM_hdr`, as `cram_reheader` runs it: every
//! `@SQ` line without `M5` gets the MD5 of its reference, when htslib can find the reference.
//!
//! `cram_reheader` gives the output no `-T` reference, so (`cram_populate_ref` without `M5`) the
//! only source is the line's `UR` FASTA, opened through its `.fai`, which is built when missing
//! (`bgzf_open_ref`), `.gzi` included for BGZF. The `.fai` entries of every FASTA loaded so far
//! stay in one table keyed by name (`refs_t.h_meta`); a later `.fai` only replaces names that
//! have no length yet. So one `UR` can supply the sequences of later `@SQ` lines, and a name
//! another FASTA already supplied keeps that FASTA's sequence. The first reference that cannot be
//! loaded ends the step (htslib switches to `embed_ref=2` and stops), with no error.
//!
//! htslib loads each sequence whole (`load_ref_portion`); samx streams it through the same
//! white-space stripping into the MD5, chunk by chunk. File names are the `UR` bytes as they are
//! (not UTF-8 ones too; on Windows, whose paths are UTF-16, read lossily).
//!
//! Where samtools crashes or hangs (KNOWN_DIFFERENCES #2), samx returns an error instead: a name
//! missing from the `.fai` its `UR` loaded (`cram_ref_load` passes a NULL file name to `strcmp`),
//! a `.fai` line with a line width but no bases per line (a division by zero), a negative line
//! width (the strip loop never ends), or a negative length once its first base reads (an MD5
//! over `(unsigned long)length` bytes).

use std::collections::HashMap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};

use samx_core::faidx::{
    self,
    bgzf::{ByteReader, FileKind, parse_gzi},
};
use samx_core::header::{Header, line_tag};

use super::md5::Md5;

/// One `ref_entry`.
#[derive(Clone, Debug, Default)]
struct Entry {
    length: i64,
    offset: i64,
    /// `int` in htslib (`strtoll` truncated to 32 bits).
    bases_per_line: i64,
    /// `int` in htslib.
    line_length: i64,
    /// The FASTA it comes from (`None` for an entry made from an `@SQ` line without `M5`).
    file: Option<Vec<u8>>,
    /// Loaded once already (`count != 0`).
    loaded: bool,
}

/// An open reference FASTA.
enum Src {
    Plain(File),
    /// BGZF (with its `.gzi`), or gzip, through which seeking fails as in htslib; and a buffer.
    Bgzf(Box<ByteReader>, Vec<u8>),
}

impl Src {
    /// `bgzf_useek`.
    fn seek(&mut self, off: u64) -> bool {
        match self {
            Src::Plain(f) => f.seek(SeekFrom::Start(off)).is_ok(),
            Src::Bgzf(r, _) => r.useek(off).is_ok(),
        }
    }

    /// Fill `out` as far as the data goes; the number of bytes read.
    fn read(&mut self, out: &mut [u8]) -> usize {
        match self {
            Src::Plain(f) => {
                let mut n = 0;
                while n < out.len() {
                    match f.read(&mut out[n..]) {
                        Ok(0) => break,
                        Ok(k) => n += k,
                        Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                        Err(_) => break,
                    }
                }
                n
            }
            Src::Bgzf(r, tmp) => {
                tmp.clear();
                let n = r.read_n(out.len(), tmp);
                out[..n].copy_from_slice(&tmp[..n]);
                n
            }
        }
    }
}

/// `refs_t`: the entries by name, the current reference file name (`refs->fn`), and the FASTA
/// open for reading sequence (`refs->fp`, kept while the file stays the same).
#[derive(Default)]
struct Refs {
    meta: HashMap<Vec<u8>, Entry>,
    file: Option<Vec<u8>>,
    open: Option<(Vec<u8>, Src)>,
}

/// Why `cram_get_ref` found no sequence: a plain failure ends the step; `Crash` is where
/// samtools crashes or hangs.
enum Fail {
    NotFound,
    Crash(String),
}

/// Add `M5` to the `@SQ` lines of `h` as `cram_reheader` does. `Err` where samtools crashes.
pub(super) fn fill(h: &mut Header) -> Result<(), String> {
    let mut lines: Vec<Vec<u8>> = h
        .text()
        .split_inclusive(|&c| c == b'\n')
        .map(|l| l.strip_suffix(b"\n").unwrap_or(l).to_vec())
        .collect();
    // `hrecs->ref`: the first `@SQ` line of each name, in order.
    let mut order: Vec<(Vec<u8>, usize)> = Vec::new();
    let mut refs = Refs::default();
    for (li, l) in lines.iter().enumerate() {
        if !l.starts_with(b"@SQ\t") {
            continue;
        }
        let Some(name) = line_tag(l, b"SN") else {
            continue;
        };
        if refs.meta.contains_key(name) {
            continue;
        }
        // `refs_from_header`: the likely file name is the M5 (a REF_PATH key).
        let file = line_tag(l, b"M5").map(<[u8]>::to_vec);
        refs.meta.insert(
            name.to_vec(),
            Entry {
                file,
                ..Entry::default()
            },
        );
        order.push((name.to_vec(), li));
    }
    // `hrecs->ref[].len`: the `LN` of each name's line, as `sanitise_SQ_lines` corrects it.
    let ln = |l: &[u8]| line_tag(l, b"LN").map_or(0, |v| strtoll(v, &mut 0));
    let mut sq: Vec<(Vec<u8>, i64)> = order
        .iter()
        .map(|(name, li)| (name.clone(), ln(&lines[*li])))
        .collect();
    let mut changed = false;
    for (k, (name, li)) in order.iter().enumerate() {
        if line_tag(&lines[*li], b"M5").is_some() {
            continue;
        }
        match ref_md5(&mut refs, name, &lines[*li], &mut sq) {
            Ok(md5) => {
                lines[*li].extend_from_slice(b"\tM5:");
                for b in md5 {
                    lines[*li].extend_from_slice(format!("{b:02x}").as_bytes());
                }
                // `sam_hdr_update_line` re-reads the line's `LN`.
                sq[k].1 = ln(&lines[*li]);
                changed = true;
            }
            Err(Fail::Crash(msg)) => return Err(msg),
            Err(Fail::NotFound) => {
                log_bytes(&[
                    b"[W::cram_get_ref] Failed to populate reference \"",
                    name,
                    b"\"",
                ]);
                eprintln!(
                    "[W::cram_get_ref] See https://www.htslib.org/doc/reference_seqs.html for further suggestions"
                );
                eprintln!(
                    "[W::cram_write_SAM_hdr] No M5 tags present and could not find reference"
                );
                eprintln!("[W::cram_write_SAM_hdr] Enabling embed_ref=2 option");
                eprintln!(
                    "[W::cram_write_SAM_hdr] NOTE: the CRAM file will be bigger than using an external reference"
                );
                break;
            }
        }
    }
    if changed {
        let mut text = Vec::with_capacity(h.text().len() + 40 * order.len());
        for l in &lines {
            text.extend_from_slice(l);
            text.push(b'\n');
        }
        h.set_text(text).map_err(|e| e.to_string())?;
    }
    Ok(())
}

/// `cram_get_ref(fd, id, 1, len)`, and the MD5 of the `len` bases it returns.
fn ref_md5(
    refs: &mut Refs,
    name: &[u8],
    line: &[u8],
    sq: &mut [(Vec<u8>, i64)],
) -> Result<[u8; 16], Fail> {
    if refs.meta[name].length == 0 {
        populate(refs, line).map_err(|()| Fail::NotFound)?;
        sanitise_sq_lines(refs, sq);
    }
    let e = refs.meta[name].clone();
    // `cram_ref_load`.
    if refs.file.is_none() {
        return Err(Fail::NotFound);
    }
    let Some(file) = e.file.clone() else {
        return Err(Fail::Crash(format!(
            "reference \"{}\" is not in the FASTA index its @SQ UR loaded",
            String::from_utf8_lossy(name)
        )));
    };
    refs.file = Some(file.clone());
    if refs.open.as_ref().is_none_or(|(f, _)| *f != file) {
        refs.open = None;
        let src = open_ref(&file).ok_or(Fail::NotFound)?;
        refs.open = Some((file, src));
    }
    let src = &mut refs.open.as_mut().expect("opened above").1;
    let md5 = portion_md5(src, &e, 1, e.length)?;
    if e.length < 0 {
        // htslib checksums `(unsigned long)length` bytes of the one base it read.
        return Err(Fail::Crash(format!(
            "malformed FASTA index: negative length for \"{}\"",
            String::from_utf8_lossy(name)
        )));
    }
    if let Some(e) = refs.meta.get_mut(name) {
        e.loaded = true;
    }
    Ok(md5)
}

/// `cram_populate_ref` for an `@SQ` line without `M5`: load the `.fai` of its `UR`.
fn populate(refs: &mut Refs, sq: &[u8]) -> Result<(), ()> {
    let ur = line_tag(sq, b"UR").ok_or(())?;
    if memchr::memmem::find(ur, b"://").is_some() && !ur.starts_with(b"file:") {
        eprintln!("[E::cram_populate_ref] UR tags pointing to remote files are not supported");
        return Err(());
    }
    let file = ur.strip_prefix(b"file:").unwrap_or(ur);
    load_fai(refs, file)
}

/// The path of a file name given as bytes (htslib passes them to `open` as they are).
fn path_of(name: &[u8]) -> std::path::PathBuf {
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        std::ffi::OsStr::from_bytes(name).into()
    }
    #[cfg(not(unix))]
    {
        // htslib's `open` takes the bytes in the ANSI code page there; Latin-1 matches it for the
        // bytes >= 0xa0 and, unlike a lossy UTF-8 reading, never turns two names into one.
        match std::str::from_utf8(name) {
            Ok(s) => s.into(),
            Err(_) => name
                .iter()
                .map(|&b| char::from(b))
                .collect::<String>()
                .into(),
        }
    }
}

/// `name` followed by `suffix`, as a path.
fn path_with(name: &[u8], suffix: &[u8]) -> std::path::PathBuf {
    path_of(&[name, suffix].concat())
}

/// `refs_load_fai(refs, fn, 0)`: open the FASTA and merge its `.fai` entries into `refs`.
fn load_fai(refs: &mut Refs, file: &[u8]) -> Result<(), ()> {
    let fai = if let Some(p) = memchr::memmem::find(file, b"##idx##") {
        refs.file = Some(file[..p].to_vec());
        file[p + b"##idx##".len()..].to_vec()
    } else if file.len() > 4 && file.ends_with(b".fai") {
        // An index named instead of the FASTA (whose name stays if one is already set).
        if refs.file.is_none() {
            refs.file = Some(file[..file.len() - 4].to_vec());
        }
        file.to_vec()
    } else {
        refs.file = Some(file.to_vec());
        [file, b".fai"].concat()
    };
    let current = refs.file.clone().unwrap_or_default();
    // `cram_populate_ref` closes the FASTA `refs_load_fai` opens; `cram_ref_load` reopens it.
    refs.open = None;
    if open_ref(&current).is_none() {
        log_bytes(&[
            b"[E::refs_load_fai] Failed to open reference file '",
            &current,
            b"'",
        ]);
        return Err(());
    }
    let mut data = Vec::new();
    if hopen_path(&fai)
        .and_then(|p| samx_core::io::open_file(path_of(p)).ok())
        .and_then(|mut f| f.read_to_end(&mut data).ok())
        .is_none()
    {
        log_bytes(&[
            b"[E::refs_load_fai] Failed to open index file '",
            &fai,
            b"'",
        ]);
        return Err(());
    }
    // `hgets` writes each line and a NUL over what the previous lines left in its buffer.
    let mut buf = vec![0u8; 8192];
    for l in hgets_lines(&data) {
        buf[..l.len()].copy_from_slice(l);
        buf[l.len()] = 0;
        let (name, e) = parse_fai_line(&buf, &current);
        // `*cp++ = 0` ends the name in the buffer, for later shorter lines to read.
        buf[name.len()] = 0;
        match refs.meta.get(&name) {
            Some(old) if old.loaded || old.length != 0 => {}
            _ => {
                refs.meta.insert(name, e);
            }
        }
    }
    Ok(())
}

/// An htslib log line made of `parts` (names and paths as raw bytes, as `%s` prints them).
fn log_bytes(parts: &[&[u8]]) {
    use std::io::Write;
    let mut e = std::io::stderr().lock();
    for p in parts {
        let _ = e.write_all(p);
    }
    let _ = e.write_all(b"\n");
}

/// `sanitise_SQ_lines`, run after each `.fai` `cram_populate_ref` loads: an `@SQ` length the
/// loaded entries contradict is reported and taken from the `.fai` (until the line is updated).
fn sanitise_sq_lines(refs: &Refs, sq: &mut [(Vec<u8>, i64)]) {
    for (name, len) in sq.iter_mut() {
        let Some(e) = refs.meta.get(name) else {
            continue;
        };
        if e.length != 0 && e.length != *len {
            log_bytes(&[
                b"[W::sanitise_SQ_lines] Header @SQ length mismatch for ref ",
                name,
                format!(", {len} vs {}", e.length as i32).as_bytes(),
            ]);
            *len = e.length;
        }
    }
}

/// The lines `hgets(line, 8192, fp)` returns: up to 8191 bytes each, newline included.
fn hgets_lines(data: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut rest = data;
    std::iter::from_fn(move || {
        if rest.is_empty() {
            return None;
        }
        let mut n = rest.len().min(8191);
        if let Some(p) = memchr::memchr(b'\n', &rest[..n]) {
            n = p + 1;
        }
        let (l, r) = rest.split_at(n);
        rest = r;
        Some(l)
    })
}

/// htslib's `isspace_c`.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `strtoll(s, &end, 10)` from `*i` on a C string (a NUL, or the end of `s`, ends it):
/// saturating, 0 without digits (and `*i` unmoved).
fn strtoll(s: &[u8], i: &mut usize) -> i64 {
    let at = |k: usize| s.get(k).copied().unwrap_or(0);
    let mut j = *i;
    while is_space(at(j)) {
        j += 1;
    }
    let neg = at(j) == b'-';
    if matches!(at(j), b'-' | b'+') {
        j += 1;
    }
    let start = j;
    let mut v: i64 = 0;
    let mut over = false;
    while at(j).is_ascii_digit() {
        let d = i64::from(at(j) - b'0');
        match v.checked_mul(10).and_then(|x| x.checked_add(d)) {
            Some(x) => v = x,
            None => over = true,
        }
        j += 1;
    }
    if j == start {
        return 0;
    }
    *i = j;
    match (over, neg) {
        (true, false) => i64::MAX,
        (true, true) => i64::MIN,
        (false, true) => -v,
        (false, false) => v,
    }
}

/// One `.fai` line as `refs_load_fai` reads it from its line buffer (the line, a NUL, then
/// whatever longer earlier lines left): name, length, offset, bases per line, width.
fn parse_fai_line(buf: &[u8], file: &[u8]) -> (Vec<u8>, Entry) {
    let at = |k: usize| buf.get(k).copied().unwrap_or(0);
    let mut i = 0;
    while at(i) != 0 && !is_space(at(i)) {
        i += 1;
    }
    let name = buf[..i.min(buf.len())].to_vec();
    // `*cp++ = 0` steps over the separator, or over the line's NUL.
    i += 1;
    let mut num = || {
        // `while (*cp && isspace_c(*cp)) cp++;` then `strtoll`.
        if at(i) == 0 {
            return 0;
        }
        strtoll(buf, &mut i)
    };
    let length = num();
    let offset = num();
    // `strtoll` into `int` fields.
    let bases_per_line = i64::from(num() as i32);
    let line_length = i64::from(num() as i32);
    (
        name,
        Entry {
            length,
            offset,
            bases_per_line,
            line_length,
            file: Some(file.to_vec()),
            loaded: false,
        },
    )
}

/// The local file `hopen` opens for `name`: a `file:` URL (`file:///p` or
/// `file://localhost/p`), a plain path, or a path whose scheme htslib does not know. `None` for
/// the schemes htslib handles itself (remote ones, `data:`), which samx does not read.
fn hopen_path(name: &[u8]) -> Option<&[u8]> {
    let b = name;
    let n = b
        .iter()
        .take(12)
        .take_while(|&&c| c.is_ascii_alphanumeric() || matches!(c, b'+' | b'-' | b'.'))
        .count();
    if !(2..12).contains(&n) || b.get(n) != Some(&b':') {
        return Some(name);
    }
    match name[..n].to_ascii_lowercase().as_slice() {
        b"file" => {
            if name.starts_with(b"file://localhost/") {
                Some(&name[16..])
            } else if name.starts_with(b"file:///") {
                Some(&name[7..])
            } else {
                None
            }
        }
        b"data" | b"preload" | b"http" | b"https" | b"ftp" | b"ftps" | b"s3" | b"s3+http"
        | b"s3+https" | b"gs" | b"gs+http" | b"gs+https" | b"mem" | b"crypt4gh" => None,
        _ => Some(name),
    }
}

/// `bgzf_open_ref(fn, "r", 0)`: build a missing `.fai` (and `.gzi`), then open the FASTA,
/// loading the `.gzi` of a compressed one (gzip included, though seeking in it then fails).
fn open_ref(path: &[u8]) -> Option<Src> {
    let path = path.strip_prefix(b"file://").unwrap_or(path);
    let local = hopen_path(path)?;
    if samx_core::io::open_file(path_with(local, b".fai")).is_err() {
        faidx::build3_named(path_of(local), Some(local), None, None).ok()?;
    }
    let mut r = ByteReader::open(path_of(local)).ok()?;
    match r.kind() {
        FileKind::Plain => samx_core::io::open_file(path_of(local))
            .ok()
            .map(Src::Plain),
        FileKind::Bgzf => {
            let mut g = Vec::new();
            samx_core::io::open_file(path_with(local, b".gzi"))
                .and_then(|mut f| f.read_to_end(&mut g))
                .ok()?;
            r.set_seek_gzi(parse_gzi(&g).ok()?);
            Some(Src::Bgzf(Box::new(r), Vec::new()))
        }
        _ => {
            samx_core::io::open_file(path_with(local, b".gzi")).ok()?;
            Some(Src::Bgzf(Box::new(r), Vec::new()))
        }
    }
}

/// Bytes read per chunk.
const CHUNK: usize = 1 << 18;

/// `load_ref_portion(fp, e, start, end)` (bases `start..=end`, uppercased), fed to an MD5 of
/// its first `length` bases.
fn portion_md5(src: &mut Src, e: &Entry, start: i64, end: i64) -> Result<[u8; 16], Fail> {
    let end = end.max(start);
    let pos = |p: i64| -> Result<i64, Fail> {
        if e.line_length == 0 {
            return Ok(p - 1);
        }
        if e.bases_per_line == 0 {
            return Err(Fail::Crash(
                "malformed FASTA index: a line width with no bases per line".into(),
            ));
        }
        let (q, r) = ((p - 1) / e.bases_per_line, (p - 1) % e.bases_per_line);
        q.checked_mul(e.line_length)
            .and_then(|x| x.checked_add(e.offset))
            .and_then(|x| x.checked_add(r))
            .ok_or(Fail::NotFound)
    };
    let offset = pos(start)?;
    let len = pos(end)?
        .checked_sub(offset)
        .and_then(|x| x.checked_add(1))
        .ok_or(Fail::NotFound)?;
    let (Ok(offset), Ok(len)) = (u64::try_from(offset), u64::try_from(len)) else {
        return Err(Fail::NotFound);
    };
    if !src.seek(offset) || len == 0 {
        return Err(Fail::NotFound);
    }
    let want = (end - start + 1) as u64;
    let strip = len != want;
    // A negative line width with no fewer bases per line: once the bases are read, htslib's
    // strip loop never moves forward (it hangs, or writes until it crashes).
    let stuck = strip && e.line_length < 0 && e.bases_per_line >= e.line_length;
    if strip && !stuck && e.bases_per_line > e.line_length {
        // htslib reads past its buffer here (undefined behaviour).
        return Err(Fail::NotFound);
    }
    let mut md5 = Md5::default();
    // The MD5 covers `length` bases (`load_ref_portion` returns at least one).
    let cap = u64::try_from(e.length).unwrap_or(0);
    let mut hashed = 0u64;
    let mut hash = |bytes: &[u8], md5: &mut Md5| {
        let take = (cap - hashed).min(bytes.len() as u64) as usize;
        md5.update(&bytes[..take]);
        hashed += take as u64;
    };
    let mut buf = vec![0u8; CHUNK.min(usize::try_from(len).unwrap_or(CHUNK))];
    let mut out = Vec::new();
    let mut st = Strip::new(len, e.bases_per_line, e.line_length);
    let mut i = 0u64;
    while i < len {
        let n = (len - i).min(buf.len() as u64) as usize;
        if src.read(&mut buf[..n]) != n {
            return Err(Fail::NotFound);
        }
        let chunk = &mut buf[..n];
        if !strip {
            chunk.make_ascii_uppercase();
            hash(chunk, &mut md5);
        } else if !stuck {
            out.clear();
            st.feed(chunk, &mut out);
            hash(&out, &mut md5);
        }
        i += n as u64;
    }
    if stuck {
        return Err(Fail::Crash(
            "malformed FASTA index: a negative line width".into(),
        ));
    }
    if strip && st.j != want {
        eprintln!("[E::load_ref_portion] Malformed reference file");
        return Err(Fail::NotFound);
    }
    Ok(md5.finish())
}

/// `load_ref_portion`'s white-space stripping, over a stream: copy up to the first white space,
/// skip white space, then while `i < len - line_length` copy `bases_per_line` bytes and skip
/// `line_length - bases_per_line`, then keep the non-space bytes of the rest. Copied bytes lose
/// bit 0x20. For `0 <= line_length` and `bases_per_line <= line_length`.
struct Strip {
    len: u64,
    line_length: u64,
    /// Bytes copied and skipped per line (a negative `bases_per_line` copies none).
    copy: u64,
    skip: u64,
    /// Input position and bytes kept.
    i: u64,
    j: u64,
    phase: Phase,
}

#[derive(Clone, Copy)]
enum Phase {
    First,
    Space,
    /// In a line: bytes still to copy, then to skip.
    Line(u64, u64),
    Tail,
}

impl Strip {
    fn new(len: u64, bases_per_line: i64, line_length: i64) -> Self {
        Self {
            len,
            line_length: u64::try_from(line_length).unwrap_or(0),
            copy: u64::try_from(bases_per_line).unwrap_or(0),
            skip: u64::try_from(line_length - bases_per_line).unwrap_or(0),
            i: 0,
            j: 0,
            phase: Phase::First,
        }
    }

    /// The phase at a line start: `while (i < len - line_length)`.
    fn line_start(&self) -> Phase {
        if self.len >= self.line_length && self.i < self.len - self.line_length {
            Phase::Line(self.copy, self.skip)
        } else {
            Phase::Tail
        }
    }

    fn feed(&mut self, mut c: &[u8], out: &mut Vec<u8>) {
        let keep = |s: &[u8], out: &mut Vec<u8>| out.extend(s.iter().map(|&b| b & !0x20));
        while !c.is_empty() {
            match self.phase {
                Phase::First => {
                    let k = c.iter().position(|&b| is_space(b)).unwrap_or(c.len());
                    keep(&c[..k], out);
                    self.advance(k, k, &mut c);
                    if !c.is_empty() {
                        self.phase = Phase::Space;
                    }
                }
                Phase::Space => {
                    let k = c.iter().position(|&b| !is_space(b)).unwrap_or(c.len());
                    self.advance(k, 0, &mut c);
                    if !c.is_empty() {
                        self.phase = self.line_start();
                    }
                }
                Phase::Line(copy, skip) if copy > 0 => {
                    let k = copy.min(c.len() as u64) as usize;
                    keep(&c[..k], out);
                    self.advance(k, k, &mut c);
                    self.phase = Phase::Line(copy - k as u64, skip);
                }
                Phase::Line(_, skip) => {
                    let k = skip.min(c.len() as u64) as usize;
                    self.advance(k, 0, &mut c);
                    self.phase = if skip == k as u64 {
                        self.line_start()
                    } else {
                        Phase::Line(0, skip - k as u64)
                    };
                }
                Phase::Tail => {
                    let before = out.len();
                    out.extend(c.iter().filter(|&&b| !is_space(b)).map(|&b| b & !0x20));
                    let kept = out.len() - before;
                    self.advance(c.len(), kept, &mut c);
                }
            }
        }
    }

    fn advance(&mut self, used: usize, kept: usize, c: &mut &[u8]) {
        self.i += used as u64;
        self.j += kept as u64;
        *c = &c[used..];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `load_ref_portion`'s strip loop as htslib writes it, on the whole buffer.
    fn strip_c(seq: &[u8], bpl: i64, ll: i64) -> Vec<u8> {
        let len = seq.len() as i64;
        let mut cp = seq.to_vec();
        let (mut i, mut j) = (0i64, 0i64);
        while i < len {
            if is_space(cp[i as usize]) {
                break;
            }
            cp[j as usize] = cp[i as usize] & !0x20;
            j += 1;
            i += 1;
        }
        while i < len && is_space(cp[i as usize]) {
            i += 1;
        }
        while i < len - ll {
            let j_end = j + bpl;
            while j < j_end {
                cp[j as usize] = cp[i as usize] & !0x20;
                j += 1;
                i += 1;
            }
            i += ll - bpl;
        }
        while i < len {
            if !is_space(cp[i as usize]) {
                cp[j as usize] = cp[i as usize] & !0x20;
                j += 1;
            }
            i += 1;
        }
        cp.truncate(j as usize);
        cp
    }

    #[test]
    fn streamed_strip_matches_htslib_loop() {
        let mut s = 9u64;
        let mut rnd = |n: u64| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 33) % n
        };
        for _ in 0..5000 {
            let (ll, bpl) = if rnd(4) == 0 {
                // A negative width with fewer bases per line still ends.
                let ll = -1 - rnd(5) as i64;
                (ll, ll - 1 - rnd(4) as i64)
            } else {
                let ll = 1 + rnd(9) as i64;
                (ll, rnd(ll as u64 + 4) as i64 - 3)
            };
            let n = rnd(80) as usize;
            let seq: Vec<u8> = (0..n).map(|_| b"acgtN \n*-\t"[rnd(10) as usize]).collect();
            let want = strip_c(&seq, bpl, ll);
            // Fed in random pieces.
            let mut st = Strip::new(n as u64, bpl, ll);
            let mut out = Vec::new();
            let mut k = 0;
            while k < n {
                let e = (k + 1 + rnd(7) as usize).min(n);
                st.feed(&seq[k..e], &mut out);
                k = e;
            }
            assert_eq!(out, want, "{seq:?} bpl {bpl} ll {ll}");
            assert_eq!(st.j as usize, want.len());
        }
    }

    #[test]
    fn strtoll_matches_c() {
        let t = |s: &[u8]| {
            let mut i = 0;
            (strtoll(s, &mut i), i)
        };
        assert_eq!(t(b"  42x"), (42, 4));
        assert_eq!(t(b"-7"), (-7, 2));
        assert_eq!(t(b"x"), (0, 0));
        assert_eq!(t(b"99999999999999999999"), (i64::MAX, 20));
        assert_eq!(t(b"5\x009"), (5, 1));
    }

    #[test]
    fn fai_lines_parse_like_refs_load_fai() {
        let (n, e) = parse_fai_line(b"chr1\t140\t6\t50\t51\n\0", b"x.fa");
        assert_eq!(n, b"chr1");
        assert_eq!(
            (e.length, e.offset, e.bases_per_line, e.line_length),
            (140, 6, 50, 51)
        );
        let (n, e) = parse_fai_line(b"only\n\0", b"x.fa");
        assert_eq!(n, b"only");
        assert_eq!((e.length, e.line_length), (0, 0));
        // `int` fields.
        let (_, e) = parse_fai_line(b"c\t10\t3\t4294967302\t4294967303\n\0", b"x.fa");
        assert_eq!((e.bases_per_line, e.line_length), (6, 7));
        // A bare last name reads on into what the previous line left in the buffer.
        let (n, e) = parse_fai_line(b"x\0\t4\t3\t4\t5\n\0", b"x.fa");
        assert_eq!(n, b"x");
        assert_eq!(
            (e.length, e.offset, e.bases_per_line, e.line_length),
            (4, 3, 4, 5)
        );
    }

    #[test]
    fn hopen_paths() {
        let h = |s: &'static str| hopen_path(s.as_bytes()).map(|p| std::str::from_utf8(p).unwrap());
        assert_eq!(h("ref.fa"), Some("ref.fa"));
        assert_eq!(h("C:/x.fa"), Some("C:/x.fa"));
        assert_eq!(h("file:///a/b.fa"), Some("/a/b.fa"));
        assert_eq!(h("file://localhost/a/b.fa"), Some("/a/b.fa"));
        assert_eq!(h("file://rel.fa"), None);
        assert_eq!(h("http://x/y.fa"), None);
        assert_eq!(h("odd:thing.fa"), Some("odd:thing.fa"));
    }

    fn md5_hex(data: &[u8]) -> String {
        let mut h = Md5::default();
        h.update(data);
        h.finish().iter().map(|b| format!("{b:02x}")).collect()
    }

    /// A header whose @SQ lines name `fa` (written with `fai`) by `UR`, after `fill`.
    fn filled(lines: &[&str], fa: &[u8], fai: &[u8]) -> Result<String, String> {
        let key = [lines.join("|").as_bytes(), fa, fai].join(&b'|');
        let dir = std::env::temp_dir().join(format!(
            "samx-m5-test-{}-{}",
            std::process::id(),
            &md5_hex(&key)[..12]
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("r.fa");
        std::fs::write(&path, fa).unwrap();
        std::fs::write(dir.join("r.fa.fai"), fai).unwrap();
        let p = path.to_string_lossy();
        let text: String = lines
            .iter()
            .map(|l| format!("{}\n", l.replace("{fa}", &p)))
            .collect();
        let mut h = Header::from_text(text.into_bytes()).unwrap();
        let r = fill(&mut h);
        let _ = std::fs::remove_dir_all(&dir);
        r.map(|()| String::from_utf8(h.text().to_vec()).unwrap())
    }

    #[test]
    fn fills_m5_from_ur() {
        let out = filled(
            &["@SQ\tSN:c\tLN:10\tUR:{fa}"],
            b">c\nACGTac\ngtNN\n",
            b"c\t10\t3\t6\t7\n",
        )
        .unwrap();
        let want = md5_hex(b"ACGTACGTNN");
        assert!(out.ends_with(&format!("\tM5:{want}\n")), "{out}");
    }

    #[test]
    fn crashes_and_hangs_of_samtools_are_errors() {
        let sq = ["@SQ\tSN:c\tLN:4\tUR:{fa}"];
        let fa = b">c\nACGT\n";
        // The UR FASTA lacks the name (samtools: strcmp on NULL).
        assert!(filled(&["@SQ\tSN:x\tLN:4\tUR:{fa}"], fa, b"c\t4\t3\t4\t5\n").is_err());
        // A line width with no bases per line (samtools: division by zero).
        assert!(filled(&sq, fa, b"c\t4\t3\t0\t5\n").is_err());
        // A readable negative length (samtools: MD5 over (unsigned long)length bytes).
        assert!(filled(&sq, fa, b"c\t-4\t3\t4\t5\n").is_err());
        // A negative line width, no fewer bases per line (samtools: the strip loop never ends).
        assert!(filled(&sq, fa, b"c\t2\t0\t-1\t-2\n").is_err());
        // With fewer bases per line the loop ends, as a malformed reference.
        let sq10 = ["@SQ\tSN:c\tLN:10\tUR:{fa}"];
        let out = filled(&sq10, b">c\nACGTACGTAC\n", b"c\t10\t3\t-5\t-2\n").unwrap();
        assert!(!out.contains("M5:"), "{out}");
        // A stuck strip whose bases cannot be read: samtools gives up first.
        let sq12 = ["@SQ\tSN:c\tLN:12\tUR:{fa}"];
        let out = filled(&sq12, fa, b"c\t12\t1000\t10\t-1\n").unwrap();
        assert!(!out.contains("M5:"), "{out}");
    }

    #[test]
    fn fai_lines_read_the_names_ends_left_in_the_buffer() {
        // The bare last name `x` reads on into "12\0" + NUL-ended "ab12": length 12, the rest
        // 0 (htslib's `*cp++ = 0` ended "ab12" there).
        let fa = b">c\nACGT\nACGTACGT\n";
        let fai = b"c\t4\t3\t4\t5\nab12\t7\t3\t4\t5\nx";
        let out = filled(&["@SQ\tSN:x\tLN:12\tUR:{fa}"], fa, fai).unwrap();
        let want = md5_hex(b">C\nACGT\nACGT");
        assert!(out.ends_with(&format!("\tM5:{want}\n")), "{out}");
    }

    /// A `UR` naming a file whose path is not UTF-8 opens that file (samtools uses the bytes
    /// as they are; checked against samtools 1.25 by hand, as the suites cannot name such a
    /// file).
    #[cfg(target_os = "linux")]
    #[test]
    fn ur_bytes_need_not_be_utf8() {
        use std::os::unix::ffi::{OsStrExt, OsStringExt};
        let dir = std::env::temp_dir()
            .join(format!("samx-m5-ur-{}", std::process::id()))
            .join(std::ffi::OsStr::from_bytes(b"d\xff\xfe"));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("r.fa"), b">c\nACGTac\ngtNN\n").unwrap();
        std::fs::write(dir.join("r.fa.fai"), b"c\t10\t3\t6\t7\n").unwrap();
        let mut text = b"@SQ\tSN:c\tLN:10\tUR:".to_vec();
        text.extend(dir.join("r.fa").into_os_string().into_vec());
        text.push(b'\n');
        let mut h = Header::from_text(text).unwrap();
        let r = fill(&mut h);
        let _ = std::fs::remove_dir_all(dir.parent().unwrap());
        r.unwrap();
        let want = md5_hex(b"ACGTACGTNN");
        assert!(
            h.text().ends_with(format!("\tM5:{want}\n").as_bytes()),
            "{}",
            String::from_utf8_lossy(h.text())
        );
    }

    #[test]
    fn a_reference_not_found_stops_quietly() {
        let out = filled(
            &[
                "@SQ\tSN:a\tLN:4\tUR:/nonexistent/x.fa",
                "@SQ\tSN:c\tLN:4\tUR:{fa}",
            ],
            b">c\nACGT\n",
            b"c\t4\t3\t4\t5\n",
        )
        .unwrap();
        assert!(!out.contains("M5:"), "{out}");
        // A negative length whose first base cannot be read: no M5 and no error, as samtools.
        let out = filled(
            &["@SQ\tSN:c\tLN:4\tUR:{fa}"],
            b">c\nACGT\n",
            b"c\t-4\t1000\t4\t5\n",
        )
        .unwrap();
        assert!(!out.contains("M5:"), "{out}");
    }
}
