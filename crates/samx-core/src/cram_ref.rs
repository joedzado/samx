//! Reference sequences for CRAM decoding, found the way htslib does (`cram/cram_io.c`).
//!
//! A sequence comes from `-T/--reference` when that FASTA has it. Otherwise
//! (`cram_populate_ref`) the `@SQ` line's `M5` checksum is looked up in `REF_CACHE` and then in
//! the local entries of `REF_PATH` (or `RAWDATA`, then `./`), and failing that its `UR` field is
//! opened as a local FASTA. samx never downloads: remote `REF_PATH` entries and remote `UR`s are
//! skipped (htslib 1.25 has no default remote `REF_PATH` either). Where htslib writes a missing
//! `.fai` next to a `UR` FASTA, samx indexes it in memory.

use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use noodles::fasta;
use noodles::sam;

use crate::header::Header;
use noodles::cram::samx_log::log;

type Fasta = fasta::io::IndexedReader<fasta::io::BufReader<File>>;

#[derive(Clone, Debug, Default)]
struct Sq {
    m5: Option<String>,
    ur: Option<String>,
}

/// The `@SQ` `M5`/`UR` fields of a CRAM file's header, filled in once the header has been read
/// (the repository is created before that), and the `(name, length)` entries of `-T`'s index.
#[derive(Clone, Default)]
pub(crate) struct HeaderRefs(
    Arc<OnceLock<HashMap<Vec<u8>, Sq>>>,
    Arc<HashMap<Vec<u8>, usize>>,
    /// The reference is another input's ([`crate::io::ReaderOptions::shared_reference`]).
    bool,
);

impl HeaderRefs {
    /// Mark the reference as another input's: [`Self::sanitise`] then leaves the header alone.
    pub(crate) fn shared(mut self, shared: bool) -> Self {
        self.2 = shared;
        self
    }

    /// htslib `sanitise_SQ_lines` (run when `-T` is loaded, before the caller gets the
    /// header): an `@SQ` whose length in `-T`'s index differs from its `LN` takes the index's
    /// length, with htslib's warning. Only the reference list changes (htslib's `target_len`,
    /// which `-a`, region ends and BAM output use); the text keeps its `LN`.
    pub(crate) fn sanitise(&self, header: Header) -> io::Result<Header> {
        if self.2 {
            return Ok(header);
        }
        let mut refs = header.parsed().reference_sequences().clone();
        let mut changed = false;
        for (name, rs) in refs.iter_mut() {
            let Some(&len) = self.1.get(name.as_slice()) else {
                continue;
            };
            let Some(len) = std::num::NonZero::new(len) else {
                continue;
            };
            if len != rs.length() {
                crate::hts_log::warning(
                    "sanitise_SQ_lines",
                    format_args!(
                        "Header @SQ length mismatch for ref {}, {} vs {}",
                        String::from_utf8_lossy(name),
                        rs.length(),
                        // htslib prints the index length as an `int`.
                        len.get() as i32
                    ),
                );
                *rs.length_mut() = len;
                changed = true;
            }
        }
        if !changed {
            return Ok(header);
        }
        Header::from_text_and_refs(header.text().to_vec(), refs)
    }

    pub(crate) fn set(&self, header: &sam::Header) {
        use sam::header::record::value::map::reference_sequence::tag;
        let map = header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| {
                let fields = rs.other_fields();
                let get = |t| {
                    fields
                        .get(&t)
                        .map(|v| String::from_utf8_lossy(v.as_ref()).into_owned())
                };
                let sq = Sq {
                    m5: get(tag::MD5_CHECKSUM),
                    ur: get(tag::URI),
                };
                (name.to_vec(), sq)
            })
            .collect();
        let _ = self.0.set(map);
    }
}

/// Open `path` as an indexed FASTA (`path.fai`, or an in-memory index when there is none).
/// htslib's `ref##idx##fai` and `ref.fai` spellings work too.
pub(crate) fn open_fasta(path: &Path) -> io::Result<Fasta> {
    let s = path.to_string_lossy();
    let (fasta, fai): (PathBuf, PathBuf) = if let Some((f, i)) = s.split_once("##idx##") {
        (f.into(), i.into())
    } else if let Some(f) = s.strip_suffix(".fai") {
        (f.into(), path.into())
    } else {
        let mut fai = path.as_os_str().to_owned();
        fai.push(".fai");
        (path.into(), fai.into())
    };
    let index = if fai.is_file() {
        fasta::fai::fs::read(&fai)?
    } else {
        fasta::fs::index(&fasta)?
    };
    fasta::io::indexed_reader::Builder::default()
        .set_index(index)
        .build_from_path(&fasta)
}

const EINVAL: i32 = 22;

/// C's `strerror` text for an OS error (Rust appends " (os error N)").
fn strerror(e: &io::Error) -> String {
    let s = e.to_string();
    match s.rfind(" (os error ") {
        Some(p) => s[..p].to_string(),
        None => s,
    }
}

/// htslib's messages when `refs_load_fai(file, is_err)` cannot open the FASTA or its index
/// (`bgzf_open_ref` building a missing `.fai`, else `perror`), recording the `errno` it leaves
/// for the caller ([`noodles::cram::samx_log::set_errno`]). Other failures log nothing.
fn log_load_failure(file: &str, is_err: bool) {
    use noodles::cram::samx_log::set_errno;
    let (r_fn, fai_fn) = if let Some((f, i)) = file.split_once("##idx##") {
        (f, i.to_string())
    } else if let Some(f) = file.strip_suffix(".fai").filter(|_| file.len() > 4) {
        (f, file.to_string())
    } else {
        (file, format!("{file}.fai"))
    };
    // `bgzf_open` reads the start of the file to tell its compression (a directory opens, then
    // fails there).
    let probe = |p: &str| -> io::Result<()> {
        use std::io::Read;
        let mut b = [0u8; 1];
        File::open(p)?.read(&mut b).map(|_| ())
    };
    let errno = |e: &io::Error| e.raw_os_error().unwrap_or(0);
    let open_fn = r_fn.strip_prefix("file://").unwrap_or(r_fn);
    let opened = if File::open(format!("{open_fn}.fai")).is_err() {
        // `fai_build` of the FASTA (whose index samx keeps in memory).
        probe(open_fn).inspect_err(|e| {
            log(format!(
                "[E::fai_build3_core] Failed to open the file {open_fn} : {}",
                strerror(e)
            )
            .as_bytes());
        })
    } else {
        probe(open_fn).inspect_err(|e| {
            log(format!("{open_fn}: {}", strerror(e)).as_bytes());
        })
    };
    if let Err(e) = opened {
        log(format!("[E::refs_load_fai] Failed to open reference file '{r_fn}'").as_bytes());
        set_errno(errno(&e));
        return;
    }
    if let Err(e) = File::open(&fai_fn) {
        log(format!("[E::refs_load_fai] Failed to open index file '{fai_fn}'").as_bytes());
        if is_err {
            log(format!("{fai_fn}: {}", strerror(&e)).as_bytes());
        }
        set_errno(errno(&e));
    }
}

/// The repository adapter: `-T` first, then the header-driven lookups.
struct Adapter {
    primary: Option<Fasta>,
    refs: HeaderRefs,
    ref_path: Option<OsString>,
    ref_cache: Option<OsString>,
    /// FASTAs opened from `UR` fields.
    ur_files: HashMap<String, Fasta>,
    /// Log htslib's messages for references that cannot be loaded (the reader's
    /// `cram_get_ref`; the writer logs its own).
    log: bool,
}

fn has_name(reader: &Fasta, name: &[u8]) -> bool {
    reader
        .index()
        .as_ref()
        .iter()
        .any(|r| <[u8]>::eq(r.name().as_ref(), name))
}

fn query(reader: &mut Fasta, name: &[u8]) -> io::Result<fasta::Record> {
    if let Some(seq) = fetch_plain(reader, name)? {
        return Ok(fasta::Record::new(
            fasta::record::Definition::new(name, None),
            fasta::record::Sequence::from(seq),
        ));
    }
    reader.query(&noodles::core::Region::new(name, ..))
}

/// `fai_fetch` of a whole sequence from an uncompressed FASTA: read the indexed byte range in one
/// go and keep the `isgraph` characters, as htslib does (`None`: not an uncompressed FASTA, or
/// the name is not indexed). Uniform lines are copied a line at a time.
fn fetch_plain(reader: &mut Fasta, name: &[u8]) -> io::Result<Option<Vec<u8>>> {
    use std::io::{Read, Seek, SeekFrom};
    let Some(rec) = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))
    else {
        return Ok(None);
    };
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get(),
        rec.line_width().get(),
    );
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(None);
    };
    if lw < lb {
        return Ok(None);
    }
    let len = usize::try_from(len).map_err(io::Error::other)?;
    let (lb, lw) = (lb as usize, lw as usize);
    let span = (len / lb) * lw + len % lb;
    r.seek(SeekFrom::Start(offset))?;
    let mut raw = Vec::with_capacity(span);
    r.by_ref().take(span as u64).read_to_end(&mut raw)?;
    // The copied bases are the FASTA's isgraph bytes, in order, exactly when every one of them
    // is isgraph and every line terminator is not. (An OR-reduction over the bases vectorises.)
    // Lines are compacted in place: a second whole-sequence buffer costs as much again in page
    // faults.
    let not_graphic = |c: u8| c.wrapping_sub(b'!') >= 94;
    let mut regular = raw.len() == span;
    if regular {
        let (mut at, mut w) = (0, 0);
        while at < raw.len() {
            let end = (at + lw).min(raw.len());
            let bases = (at + lb).min(end);
            regular &= raw[bases..end].iter().all(|&c| not_graphic(c));
            raw.copy_within(at..bases, w);
            w += bases - at;
            at = end;
        }
        raw.truncate(w);
        regular &= raw.iter().fold(0u8, |a, &c| a | u8::from(not_graphic(c))) == 0;
    }
    if !regular {
        // Irregular lines: keep every isgraph byte, reading on until `len` of them or EOF.
        r.seek(SeekFrom::Start(offset))?;
        raw.clear();
        let mut buf = [0u8; 1 << 16];
        while raw.len() < len {
            let n = r.read(&mut buf)?;
            if n == 0 {
                break;
            }
            raw.extend(buf[..n].iter().copied().filter(u8::is_ascii_graphic));
        }
    }
    raw.truncate(len);
    Ok(Some(raw))
}

/// `fai_retrieve` of bases `lo..hi` (0-based) of an indexed sequence in an uncompressed FASTA, as
/// htslib reads a slice's part of a reference: from the byte the `.fai` line layout gives for
/// `lo`, the next `hi - lo` `isgraph` characters. `None`: not an uncompressed FASTA, the name is
/// not indexed, or the file ends first (the caller then loads the whole sequence).
fn fetch_plain_range(
    reader: &mut Fasta,
    name: &[u8],
    lo: usize,
    hi: usize,
) -> io::Result<Option<Vec<u8>>> {
    use std::io::{Read, Seek, SeekFrom};
    let Some(rec) = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))
    else {
        return Ok(None);
    };
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get() as usize,
        rec.line_width().get() as usize,
    );
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(None);
    };
    if lw < lb || lb == 0 || lo >= hi || hi as u64 > len {
        return Ok(None);
    }
    let at = |i: usize| offset + ((i / lb) * lw + i % lb) as u64;
    let n = hi - lo;
    r.seek(SeekFrom::Start(at(lo)))?;
    let mut raw = Vec::with_capacity((at(hi - 1) - at(lo) + 1) as usize);
    r.by_ref()
        .take(at(hi - 1) - at(lo) + 1)
        .read_to_end(&mut raw)?;
    raw.retain(u8::is_ascii_graphic);
    let mut buf = [0u8; 4096];
    while raw.len() < n {
        let k = r.read(&mut buf)?;
        if k == 0 {
            return Ok(None);
        }
        raw.extend(buf[..k].iter().copied().filter(u8::is_ascii_graphic));
    }
    raw.truncate(n);
    Ok(Some(raw))
}

impl fasta::repository::Adapter for Adapter {
    // Ranges come from the `-T` FASTA only; other sources load whole sequences.
    fn length(&mut self, name: &[u8]) -> Option<usize> {
        let r = self.primary.as_ref()?;
        let rec = r
            .index()
            .as_ref()
            .iter()
            .find(|r| <[u8]>::eq(r.name().as_ref(), name))?;
        usize::try_from(rec.length()).ok()
    }

    fn get_range(&mut self, name: &[u8], lo: usize, hi: usize) -> Option<io::Result<Vec<u8>>> {
        let r = self.primary.as_mut()?;
        fetch_plain_range(r, name, lo, hi).transpose()
    }

    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        // The error a failed lookup leaves is this lookup's (whichever thread made the last).
        noodles::cram::samx_log::set_errno(0);
        let found = self.find(name);
        if found.is_none() && self.log {
            let mut m = b"[W::cram_get_ref] Failed to populate reference \"".to_vec();
            m.extend_from_slice(name);
            m.push(b'"');
            log(&m);
            log(b"[W::cram_get_ref] See https://www.htslib.org/doc/reference_seqs.html for further suggestions");
        }
        found
    }
}

impl Adapter {
    /// `cram_populate_ref`: `-T`, then `M5` in `REF_CACHE`/`REF_PATH`, then `UR`.
    fn find(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        if let Some(r) = &mut self.primary
            && has_name(r, name)
        {
            return Some(query(r, name));
        }
        let sq = self.refs.0.get()?.get(name)?.clone();
        if let Some(m5) = &sq.m5
            && let Some(seq) = self.by_md5(m5)
        {
            return Some(Ok(fasta::Record::new(
                fasta::record::Definition::new(name, None),
                fasta::record::Sequence::from(seq),
            )));
        }
        let ur = sq.ur?;
        // `file:` is stripped; any other URL is remote, which htslib refuses too.
        let path = match ur.strip_prefix("file:") {
            Some(p) => p.to_string(),
            None if ur.contains("://") => return None,
            None => ur,
        };
        // A FASTA that failed to open is tried again (with htslib's messages) each time.
        if !self.ur_files.contains_key(&path) {
            match open_fasta(Path::new(&path)) {
                Ok(r) => {
                    self.ur_files.insert(path.clone(), r);
                }
                Err(_) => {
                    if self.log {
                        log_load_failure(&path, false);
                    }
                    return None;
                }
            }
        }
        let reader = self.ur_files.get_mut(&path)?;
        if !has_name(reader, name) {
            return None;
        }
        Some(query(reader, name))
    }
}

impl Adapter {
    /// `REF_CACHE`, then the local entries of `REF_PATH`: a file holding the bare sequence.
    fn by_md5(&self, m5: &str) -> Option<Vec<u8>> {
        if let Some(cache) = self.ref_cache.as_ref().and_then(|c| c.to_str())
            && !cache.is_empty()
        {
            let p = expand_path(m5, cache, usize::MAX);
            if let Some(seq) = read_seq(Path::new(&p)) {
                return Some(seq);
            }
        }
        let path = match &self.ref_path {
            Some(p) => p.to_string_lossy().into_owned(),
            None => std::env::var("RAWDATA").unwrap_or_default(),
        };
        for dir in search_path(&path) {
            if dir.starts_with("URL=") || dir.contains("://") {
                continue;
            }
            let p = expand_path(m5, &dir, usize::MAX);
            if let Some(seq) = read_seq(Path::new(&p)) {
                return Some(seq);
            }
        }
        None
    }
}

/// A reference file found by checksum holds the bases alone; htslib upper-cases them.
fn read_seq(path: &Path) -> Option<Vec<u8>> {
    if !path.is_file() {
        return None;
    }
    let mut seq = std::fs::read(path).ok()?;
    seq.retain(|b| !b.is_ascii_whitespace());
    seq.make_ascii_uppercase();
    Some(seq)
}

const PATH_SEP: char = if cfg!(windows) { ';' } else { ':' };

/// `tokenise_search_path`: split on `:` (`;` on Windows) with `::` as an escaped colon, keep
/// `http:`/`https:`/`ftp:` URLs whole, skip blank entries, and end with `./`.
fn search_path(s: &str) -> Vec<String> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut i = 0;
    while i < b.len() {
        if PATH_SEP == ':' && b[i] == b':' && b.get(i + 1) == Some(&b':') {
            cur.push(':');
            i += 2;
            continue;
        }
        if PATH_SEP == ':' && (i == 0 || b[i - 1] == b':') {
            let rest = &s[i..];
            let url = ["http:", "https:", "ftp:", "|http:", "|https:", "|ftp:"]
                .iter()
                .chain(["URL=http:", "URL=https:", "URL=ftp:"].iter())
                .any(|p| rest.starts_with(p));
            if url {
                // The scheme, `//`, then host[:port] up to the path.
                let end = rest.find("://").map_or(rest.len(), |k| k + 3);
                let host_end = rest[end..].find('/').map_or(rest.len(), |k| end + k);
                cur.push_str(&rest[..host_end]);
                i += host_end;
                continue;
            }
        }
        let c = s[i..].chars().next().unwrap_or_default();
        if c == PATH_SEP {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(c);
        }
        i += c.len_utf8();
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out.push("./".into());
    out
}

/// `expand_path`: `%s` / `%<n>s` in `dir` take the whole / the next `n` characters of `file`,
/// and what is left of `file` is appended as `/rest`. `./` and absolute `file`s stand alone.
fn expand_path(file: &str, dir: &str, max_digits: usize) -> String {
    let mut dir = dir;
    while dir.len() > 1 && dir.ends_with('/') {
        dir = &dir[..dir.len() - 1];
    }
    if file.starts_with('/') || dir == "." {
        return file.to_string();
    }
    let mut out = String::new();
    let mut file = file;
    let mut rest = dir;
    while let Some(k) = rest.find('%') {
        let after = &rest[k + 1..];
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        if after.as_bytes().get(digits) != Some(&b's') || digits > max_digits {
            // Not `%<n>s`: copied as is (up to and including the next character).
            let e = (k + 1 + digits + 1).min(rest.len());
            out.push_str(&rest[..e]);
            rest = &rest[e..];
            continue;
        }
        out.push_str(&rest[..k]);
        let n: usize = after[..digits].parse().unwrap_or(0);
        let take = if n > 0 { n.min(file.len()) } else { file.len() };
        out.push_str(&file[..take]);
        file = &file[take..];
        rest = &after[digits + 1..];
    }
    out.push_str(rest);
    if !file.is_empty() {
        if !out.is_empty() && !out.ends_with('/') {
            out.push('/');
        }
        out.push_str(file);
    }
    out
}

/// [`repository`] for a file whose header has been read already.
pub fn repository_for(
    reference: Option<&Path>,
    header: &sam::Header,
) -> io::Result<fasta::Repository> {
    let (repo, refs) = repository(reference)?;
    refs.set(header);
    Ok(repo)
}

/// The repository for a CRAM reader: `-T` (if given) with htslib's fallbacks. The returned
/// [`HeaderRefs`] must be [set](HeaderRefs::set) from the file's header before records are read.
pub(crate) fn repository(reference: Option<&Path>) -> io::Result<(fasta::Repository, HeaderRefs)> {
    // htslib's `cram_load_reference` failing makes the open fail with `EINVAL`.
    let primary = reference
        .map(|p| {
            open_fasta(p).map_err(|_| {
                log_load_failure(&p.to_string_lossy(), true);
                io::Error::from_raw_os_error(EINVAL)
            })
        })
        .transpose()?;
    let mut lengths = HashMap::new();
    if let Some(r) = &primary {
        for rec in r.index().as_ref() {
            let name: &[u8] = rec.name().as_ref();
            lengths
                .entry(name.to_vec())
                .or_insert(rec.length() as usize);
        }
    }
    let refs = HeaderRefs(Arc::default(), Arc::new(lengths), false);
    let adapter = Adapter {
        primary,
        refs: refs.clone(),
        ref_path: std::env::var_os("REF_PATH"),
        ref_cache: std::env::var_os("REF_CACHE"),
        ur_files: HashMap::new(),
        log: true,
    };
    Ok((fasta::Repository::new(adapter), refs))
}

/// Reference sequences for the CRAM writer (`cram_get_ref`): the same lookups as
/// [`repository`] (`-T`, then `M5` in `REF_CACHE`/`REF_PATH`, then `UR`), without the
/// repository's cache, so the writer decides what stays in memory.
pub(crate) struct RefLoader(Adapter);

impl RefLoader {
    /// `header_text`: the SAM header being written; its `@SQ` lines give `M5` and `UR` (a BAM
    /// input's parsed header holds only names and lengths).
    pub(crate) fn new(reference: Option<&Path>, header_text: &[u8]) -> io::Result<Self> {
        let primary = reference.map(open_fasta).transpose()?;
        let refs = HeaderRefs::default();
        let tag = |l: &[u8], t: &[u8; 2]| {
            crate::header::line_tag(l, t).map(|v| String::from_utf8_lossy(v).into_owned())
        };
        let map = header_text
            .split(|&c| c == b'\n')
            .filter(|l| l.starts_with(b"@SQ\t"))
            .filter_map(|l| {
                let name = crate::header::line_tag(l, b"SN")?.to_vec();
                Some((
                    name,
                    Sq {
                        m5: tag(l, b"M5"),
                        ur: tag(l, b"UR"),
                    },
                ))
            })
            .fold(HashMap::new(), |mut m, (k, v)| {
                // htslib keeps the first `@SQ` of a name.
                m.entry(k).or_insert(v);
                m
            });
        let _ = refs.0.set(map);
        Ok(Self(Adapter {
            primary,
            refs,
            ref_path: std::env::var_os("REF_PATH"),
            ref_cache: std::env::var_os("REF_CACHE"),
            ur_files: HashMap::new(),
            log: false,
        }))
    }

    /// The bases of reference `name` as stored (`None`: not found anywhere).
    pub(crate) fn load(&mut self, name: &[u8]) -> Option<io::Result<Vec<u8>>> {
        use fasta::repository::Adapter as _;
        Some(self.0.get(name)?.map(|r| r.sequence().as_ref().to_vec()))
    }

    /// [`Self::load`] into `seq`, reusing `seq` and the scratch `raw`: the CRAM header's `M5`
    /// pass reads every reference once, and fresh buffers of a chromosome's size per sequence
    /// cost more in page faults than the read itself.
    pub(crate) fn load_into(
        &mut self,
        name: &[u8],
        raw: &mut Vec<u8>,
        seq: &mut Vec<u8>,
    ) -> Option<io::Result<()>> {
        if let Some(r) = &mut self.0.primary
            && has_name(r, name)
        {
            match fetch_plain_into(r, name, raw, seq) {
                Ok(true) => return Some(Ok(())),
                Ok(false) => {}
                Err(e) => return Some(Err(e)),
            }
        }
        Some(self.load(name)?.map(|s| *seq = s))
    }

    /// The length `-T`'s index gives `name`.
    pub(crate) fn primary_length(&self, name: &[u8]) -> Option<u64> {
        self.0
            .primary
            .as_ref()?
            .index()
            .as_ref()
            .iter()
            .find(|r| <[u8]>::eq(r.name().as_ref(), name))
            .map(|r| r.length())
    }

    /// Whether `-T` has `name` (htslib then fetches it from there).
    pub(crate) fn in_primary(&self, name: &[u8]) -> bool {
        self.0.primary.as_ref().is_some_and(|r| has_name(r, name))
    }

    /// The `@SQ` `UR` of `name` as htslib's `cram_populate_ref` falls back to it: `Ok(path)`
    /// for a local file (`file:` stripped), `Err(())` for a remote URL, `None` without a `UR`.
    pub(crate) fn ur(&self, name: &[u8]) -> Option<Result<String, ()>> {
        let ur = self.0.refs.0.get()?.get(name)?.ur.clone()?;
        Some(match ur.strip_prefix("file:") {
            Some(p) => Ok(p.to_string()),
            None if ur.contains("://") => Err(()),
            None => Ok(ur),
        })
    }
}

/// [`fetch_plain`] into reused buffers, with the same result (`false`: not an uncompressed
/// FASTA, or the name is not indexed).
fn fetch_plain_into(
    reader: &mut Fasta,
    name: &[u8],
    raw: &mut Vec<u8>,
    seq: &mut Vec<u8>,
) -> io::Result<bool> {
    use std::io::{Read, Seek, SeekFrom};
    let Some(rec) = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))
    else {
        return Ok(false);
    };
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get(),
        rec.line_width().get(),
    );
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(false);
    };
    if lw < lb {
        return Ok(false);
    }
    let len = usize::try_from(len).map_err(io::Error::other)?;
    let (lb, lw) = (lb as usize, lw as usize);
    let span = (len / lb) * lw + len % lb;
    r.seek(SeekFrom::Start(offset))?;
    raw.clear();
    raw.reserve(span);
    r.by_ref().take(span as u64).read_to_end(raw)?;
    let not_graphic = |c: u8| c.wrapping_sub(b'!') >= 94;
    seq.clear();
    seq.reserve(len);
    let mut regular = raw.len() == span;
    if regular {
        for line in raw.chunks(lw) {
            let (bases, end) = line.split_at(lb.min(line.len()));
            seq.extend_from_slice(bases);
            regular &= end.iter().all(|&c| not_graphic(c));
        }
        regular &= seq.iter().fold(0u8, |a, &c| a | u8::from(not_graphic(c))) == 0;
    }
    if !regular {
        seq.clear();
        seq.extend(raw.iter().copied().filter(u8::is_ascii_graphic));
        let mut buf = [0u8; 1 << 16];
        while seq.len() < len {
            let n = r.read(&mut buf)?;
            if n == 0 {
                break;
            }
            seq.extend(buf[..n].iter().copied().filter(u8::is_ascii_graphic));
        }
    }
    seq.truncate(len);
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fetch_matches_noodles() {
        let dir = std::env::temp_dir().join(format!("samx-cram-ref-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (name, text) in [
            (
                "lf.fa",
                &b">a desc\nACGTacgtNN\nACGTacgtNN\nACG\n>b\nTTTT\nTT\n"[..],
            ),
            ("crlf.fa", b">a\r\nACGTA\r\nCGTAC\r\nG\r\n>b\r\nNNNN\r\n"),
        ] {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            for seq in [&b"a"[..], b"b"] {
                let mut r = open_fasta(&path).unwrap();
                let fast = fetch_plain(&mut r, seq).unwrap().expect("plain FASTA");
                let mut r = open_fasta(&path).unwrap();
                let slow = r.query(&noodles::core::Region::new(seq, ..)).unwrap();
                assert_eq!(fast, slow.sequence().as_ref(), "{name} {seq:?}");
                // Every range reads as the same bases as the whole sequence.
                for lo in 0..fast.len() {
                    for hi in lo + 1..=fast.len() {
                        let mut r = open_fasta(&path).unwrap();
                        let part = fetch_plain_range(&mut r, seq, lo, hi).unwrap();
                        assert_eq!(
                            part.as_deref(),
                            Some(&fast[lo..hi]),
                            "{name} {seq:?} {lo}..{hi}"
                        );
                    }
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn expands_like_htslib() {
        let m5 = "6aef897c3d6ff0c78aff06ac189178dd";
        assert_eq!(
            expand_path(m5, "/c/%2s/%2s/%s", usize::MAX),
            "/c/6a/ef/897c3d6ff0c78aff06ac189178dd"
        );
        assert_eq!(expand_path(m5, "/refs/", usize::MAX), format!("/refs/{m5}"));
        assert_eq!(expand_path(m5, ".", usize::MAX), m5);
        assert_eq!(
            expand_path(m5, "/a%x/b", usize::MAX),
            format!("/a%x/b/{m5}")
        );
        assert_eq!(
            expand_path(m5, "/a/%s.fa", usize::MAX),
            format!("/a/{m5}.fa")
        );
    }

    #[cfg(not(windows))]
    #[test]
    fn tokenises_like_htslib() {
        assert_eq!(search_path(""), vec!["./"]);
        assert_eq!(search_path(":"), vec!["./"]);
        assert_eq!(search_path("/a::b:/c"), vec!["/a:b", "/c", "./"]);
        assert_eq!(
            search_path("https://h:8/x/%s:/d"),
            vec!["https://h:8/x/%s", "/d", "./"]
        );
    }
}
