//! Filter expressions (`samx view -e`, `--input-fmt-option filter=`): a port of htslib's `hts_expr.c` / `sam.c` filter
//! semantics (samtools 1.25 / htslib 1.25).
//!
//! htslib parses and evaluates in a single recursive-descent pass over the expression text, for every
//! record; syntax errors therefore surface when the first record is evaluated (not when the filter is
//! created). This port keeps that structure deliberately, including the value record `Val` (with its
//! stale fields) because several observable behaviours (undefined/"null" propagation, `is_true`
//! overrides, the regex cache keyed by evaluation order) depend on it.

pub mod posix;

use std::cmp::Ordering;
use std::sync::Mutex;

use crate::header::Header;
use crate::raw::RawRecord;
use crate::sort::record::{aux_get, aux2f, aux2i, le_i32};
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record_buf::data::field::Value;

/// `bam_aux_get` of an absent tag sets `errno = ENOENT`, which a later error report shows.
static STALE_ENOENT: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Write one of htslib's stderr lines for a failed evaluation. On a reader thread that keeps
/// its log lines (`samx_log::capture`) they wait with the record's other lines, so they show
/// where the consumer reaches the failed read.
fn say(line: &str) {
    noodles::sam::samx_log::log(line.as_bytes());
}

const MAX_REGEX: usize = 10;
const MAX_DEPTH: u32 = 100;

/// A compiled filter expression (htslib `hts_filter_t`: just the text plus a regex cache).
#[derive(Debug)]
pub struct Filter {
    src: Vec<u8>,
    regexes: Mutex<Cache>,
}

/// What evaluation learns about the expression text that no record changes: compiled regexes (in
/// evaluation order, as htslib caches them) and, per text position, the number `str2dbl` reads
/// there and the symbol `lookup` resolves there. htslib re-parses the text for every record;
/// caching these keeps the same parse while skipping the repeated work.
#[derive(Debug, Default)]
struct Cache {
    regexes: Vec<regex::bytes::Regex>,
    /// `str2dbl` at each position: (value, end).
    nums: Vec<Option<(f64, usize)>>,
    /// `lookup`'s symbol at each position: `Some(None)` when no symbol starts there.
    syms: Vec<Option<Option<(Sym, usize)>>>,
}

/// A record field or tag `lookup` can name (`bam_sym_lookup`).
#[derive(Debug, Clone, Copy)]
enum Sym {
    Cigar,
    Endpos,
    /// `flag`, or `flag.<name>` with that name's bit.
    Flag(Option<u16>),
    Hclen,
    Library,
    Mapq,
    Mpos,
    Mrname,
    Mrefid,
    Ncigar,
    Pos,
    Pnext,
    Qlen,
    Qname,
    Qual,
    Rlen,
    Rname,
    Rnext,
    Refid,
    Seq,
    Sclen,
    Tlen,
    Aux(u8, u8),
}

/// Error compiling or evaluating an expression (htslib reports these and fails the command).
#[derive(Debug)]
pub struct ExprError(pub String);

impl std::fmt::Display for ExprError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for ExprError {}

/// `--input-fmt-option filter=EXPR`: htslib's `fp->filter`, which `sam_read1` and `sam_itr_next`
/// apply to every SAM, BAM and CRAM record they read (not to FASTA/FASTQ input), so the command
/// never sees a record the expression rejects. Cheap to clone (shared state).
#[derive(Clone, Debug)]
pub struct RecordFilter {
    filter: std::sync::Arc<Filter>,
    header: std::sync::Arc<Header>,
}

/// A record failed to evaluate ([`Filter`] has printed `[E::sam_passes_filter] ...`): the read
/// fails, as `sam_read1` returns -2. The text is the stale `errno` htslib would show after a
/// command's own message (`ENOENT`, or empty).
pub fn filter_error(e: ExprError) -> std::io::Error {
    std::io::Error::other(e)
}

/// Whether `e` is a [`filter_error`] (the reason has been printed), with its stale-errno text.
pub fn as_filter_error(e: &std::io::Error) -> Option<&ExprError> {
    e.get_ref().and_then(|x| x.downcast_ref::<ExprError>())
}

impl RecordFilter {
    /// The filter `filter=EXPR` sets (the last one given wins, as in `hts_opt_apply`), evaluated
    /// against `header` (`fp->bam_header`). `None` without one.
    pub fn from_opts<'a>(
        opts: impl IntoIterator<Item = (&'a str, &'a str)>,
        header: &Header,
    ) -> Option<Self> {
        let expr = opts
            .into_iter()
            .filter(|(n, _)| n.eq_ignore_ascii_case("filter"))
            .last()?
            .1;
        Some(Self::new(expr, header))
    }

    pub fn new(expr: &str, header: &Header) -> Self {
        let filter = Filter::compile(expr).expect("compile only stores the text");
        Self {
            filter: std::sync::Arc::new(filter),
            header: std::sync::Arc::new(header.clone()),
        }
    }

    /// `sam_passes_filter` on a raw record as `bam_read1` leaves it: `Ok(false)` drops it,
    /// `Err` ([`filter_error`]) fails the read.
    pub fn keep_raw(&self, rec: &[u8]) -> std::io::Result<bool> {
        self.filter
            .passes_raw(&self.header, rec)
            .map_err(filter_error)
    }

    /// [`Self::keep_raw`] for a decoded record.
    pub fn keep_buf(&self, rec: &RecordBuf) -> std::io::Result<bool> {
        self.filter.passes(&self.header, rec).map_err(filter_error)
    }
}

impl Filter {
    /// Whether the expression text contains `word` anywhere (a conservative "may use" test).
    pub fn mentions(&self, word: &[u8]) -> bool {
        self.src.windows(word.len()).any(|w| w == word)
    }

    /// Parse an expression (htslib `hts_filter_init`). Like htslib this only stores the text; syntax
    /// errors are reported when a record is evaluated.
    pub fn compile(src: &str) -> Result<Self, ExprError> {
        Ok(Filter {
            src: src.as_bytes().to_vec(),
            regexes: Mutex::new(Cache::default()),
        })
    }

    /// Evaluate for one record (htslib `sam_passes_filter`): Ok(true) keeps the record.
    pub fn passes(&self, header: &Header, record: &RecordBuf) -> Result<bool, ExprError> {
        self.passes_rec(header, RecRef::Buf(record))
    }

    /// [`Filter::passes`] for a raw BAM record (as `from_bam_block` leaves it).
    pub fn passes_raw(&self, header: &Header, record: &[u8]) -> Result<bool, ExprError> {
        self.passes_rec(header, RecRef::Raw(record))
    }

    fn passes_rec(&self, header: &Header, record: RecRef<'_>) -> Result<bool, ExprError> {
        let mut cache = self
            .regexes
            .lock()
            .map_err(|_| ExprError("filter state poisoned".into()))?;
        let mut ev = Ev {
            src: &self.src,
            rec: Rec {
                h: header,
                r: record,
                mem: match record {
                    RecRef::Raw(b) => crate::raw::mem_view(b),
                    RecRef::Buf(_) => (&[], &[]),
                },
            },
            depth: 0,
            curr_regex: 0,
            cache: &mut cache,
        };
        ev.eval().map_err(|()| {
            say("[E::sam_passes_filter] Couldn't process filter expression");
            // The caller shows a stale `errno` after the message when there is one.
            ExprError(if STALE_ENOENT.load(std::sync::atomic::Ordering::Relaxed) {
                "ENOENT".to_string()
            } else {
                String::new()
            })
        })
    }
}

type R = Result<(), ()>;

/// htslib `hts_expr_val_t`.
#[derive(Clone, Default)]
struct Val {
    is_str: bool,
    d: f64,
    /// `s.s`; `None` models a NULL pointer (a null string), `Some` an allocated (possibly empty) one.
    s: Option<Vec<u8>>,
    is_true: bool,
}

impl Val {
    fn exists(&self) -> bool {
        !(self.is_str && self.s.is_none()) && !(!self.is_str && self.d.is_nan())
    }

    fn exists_t(&self) -> bool {
        self.is_true || self.exists()
    }

    fn undef(&mut self) {
        if let Some(s) = &mut self.s {
            s.clear();
        }
        self.is_true = false;
        self.is_str = false;
        self.d = f64::NAN;
    }

    fn set_str(&mut self, bytes: Vec<u8>) {
        self.s = Some(bytes);
        self.is_str = true;
    }

    /// The string as C code sees it: up to the first NUL.
    fn cstr(&self) -> Option<&[u8]> {
        self.s
            .as_deref()
            .map(|s| &s[..s.iter().position(|&b| b == 0).unwrap_or(s.len())])
    }

    fn slen(&self) -> usize {
        self.s.as_ref().map_or(0, Vec::len)
    }

    /// `is_true || (is_str && s.s) || d`
    fn truthy(&self) -> bool {
        self.is_true || (self.is_str && self.s.is_some()) || self.d != 0.0
    }
}

fn is_valid(d: f64) -> bool {
    const LIM: f64 = (1i64 << 53) as f64;
    d.is_finite() && d > -LIM && d < LIM
}

#[derive(Clone, Copy)]
enum RecRef<'a> {
    Buf(&'a RecordBuf),
    Raw(&'a [u8]),
}

struct Rec<'a> {
    h: &'a Header,
    r: RecRef<'a>,
    /// For raw records, htslib's in-memory CIGAR and aux bytes ([`crate::raw::mem_view`]),
    /// worked out once per record.
    mem: (&'a [u8], &'a [u8]),
}

/// An aux value as `bam_sym_lookup` sees it.
enum AuxVal {
    Str(Vec<u8>),
    Num(f64),
    /// B arrays: "not yet supported by filters".
    Unsupported(u8),
}

/// The BAM op code of a CIGAR kind.
fn kind_code(k: Kind) -> u32 {
    match k {
        Kind::Match => 0,
        Kind::Insertion => 1,
        Kind::Deletion => 2,
        Kind::Skip => 3,
        Kind::SoftClip => 4,
        Kind::HardClip => 5,
        Kind::Pad => 6,
        Kind::SequenceMatch => 7,
        Kind::SequenceMismatch => 8,
        Kind::Back => 9,
    }
}

const BAM_CSOFT_CLIP: u32 = 4;
const BAM_CHARD_CLIP: u32 = 5;

/// The C string at the start of `v` (up to its NUL, or all of it).
fn c_str(v: &[u8]) -> &[u8] {
    v.iter().position(|&b| b == 0).map_or(v, |i| &v[..i])
}

impl Rec<'_> {
    /// CIGAR ops as (BAM op code, length): the real CIGAR, as htslib holds it.
    fn ops(&self) -> Vec<(u32, i64)> {
        match self.r {
            RecRef::Buf(r) => r
                .cigar()
                .as_ref()
                .iter()
                .map(|o| (kind_code(o.kind()), o.len() as i64))
                .collect(),
            RecRef::Raw(_) => self
                .mem
                .0
                .as_chunks::<4>()
                .0
                .iter()
                .map(|c| {
                    let c = u32::from_le_bytes(*c);
                    (c & 0xf, i64::from(c >> 4))
                })
                .collect(),
        }
    }

    fn flag(&self) -> u16 {
        match self.r {
            RecRef::Buf(r) => u16::from(r.flags()),
            RecRef::Raw(b) => b.flag(),
        }
    }

    /// 0-based position, -1 when unset.
    fn start0(&self) -> i64 {
        match self.r {
            RecRef::Buf(r) => r
                .alignment_start()
                .map_or(-1, |p| usize::from(p) as i64 - 1),
            RecRef::Raw(b) => i64::from(b.pos()),
        }
    }

    fn mstart0(&self) -> i64 {
        match self.r {
            RecRef::Buf(r) => r
                .mate_alignment_start()
                .map_or(-1, |p| usize::from(p) as i64 - 1),
            RecRef::Raw(b) => i64::from(b.mpos()),
        }
    }

    fn mapq(&self) -> u8 {
        match self.r {
            RecRef::Buf(r) => r.mapping_quality().map_or(255, |m| m.get()),
            RecRef::Raw(b) => b[9],
        }
    }

    /// Reference id, -1 when unset.
    fn tid(&self) -> i64 {
        match self.r {
            RecRef::Buf(r) => r.reference_sequence_id().map_or(-1, |i| i as i64),
            RecRef::Raw(b) => i64::from(b.tid()),
        }
    }

    fn mtid(&self) -> i64 {
        match self.r {
            RecRef::Buf(r) => r.mate_reference_sequence_id().map_or(-1, |i| i as i64),
            RecRef::Raw(b) => i64::from(b.mtid()),
        }
    }

    fn tlen(&self) -> i32 {
        match self.r {
            RecRef::Buf(r) => r.template_length(),
            RecRef::Raw(b) => le_i32(&b[28..]),
        }
    }

    fn qname(&self) -> Vec<u8> {
        match self.r {
            RecRef::Buf(r) => r.name().map_or_else(Vec::new, |n| n.to_vec()),
            RecRef::Raw(b) => c_str(b.qname()).to_vec(),
        }
    }

    /// `bam_get_qual`: one byte per base, 0xff when absent.
    fn qual(&self) -> Vec<u8> {
        match self.r {
            RecRef::Buf(r) => {
                let quals: &[u8] = r.quality_scores().as_ref();
                if quals.is_empty() {
                    vec![0xff; r.sequence().len()]
                } else {
                    quals.to_vec()
                }
            }
            RecRef::Raw(b) => {
                let l = b.l_seq();
                let at = 32 + b.l_read_name() + 4 * b.n_cigar() + l.div_ceil(2);
                b[at..at + l].to_vec()
            }
        }
    }

    fn seq(&self) -> Vec<u8> {
        match self.r {
            RecRef::Buf(r) => r
                .sequence()
                .as_ref()
                .iter()
                .map(|&b| nt16_char(b))
                .collect(),
            RecRef::Raw(b) => {
                let mut out = Vec::new();
                crate::raw::sam::push_seq(b, &mut out);
                out
            }
        }
    }

    /// `bam_aux_get` (`None` when absent or the aux data is corrupt).
    fn aux(&self, tag: [u8; 2]) -> Option<AuxVal> {
        match self.r {
            RecRef::Buf(r) => Some(match r.data().get(&tag)? {
                Value::String(s) | Value::Hex(s) => AuxVal::Str(s.to_vec()),
                Value::Character(c) => AuxVal::Str(vec![*c]),
                Value::Int8(n) => AuxVal::Num(f64::from(*n)),
                Value::UInt8(n) => AuxVal::Num(f64::from(*n)),
                Value::Int16(n) => AuxVal::Num(f64::from(*n)),
                Value::UInt16(n) => AuxVal::Num(f64::from(*n)),
                Value::Int32(n) => AuxVal::Num(f64::from(*n)),
                Value::UInt32(n) => AuxVal::Num(f64::from(*n)),
                Value::Float(f) => AuxVal::Num(f64::from(*f)),
                Value::Double(f) => AuxVal::Num(*f),
                Value::Array(_) => AuxVal::Unsupported(b'B'),
            }),
            RecRef::Raw(_) => {
                let aux = self.mem.1;
                let i = aux_get(aux, tag).ok().flatten()?;
                let v = &aux[i..];
                Some(match v[0] {
                    b'Z' | b'H' => AuxVal::Str(c_str(&v[1..]).to_vec()),
                    b'A' => AuxVal::Str(vec![v[1]]),
                    b'c' | b'C' | b's' | b'S' | b'i' | b'I' => AuxVal::Num(aux2i(v) as f64),
                    b'f' | b'd' => AuxVal::Num(aux2f(v)),
                    t => AuxVal::Unsupported(t),
                })
            }
        }
    }

    /// The `RG` value `bam_get_library` looks up.
    fn read_group(&self) -> Option<Vec<u8>> {
        match self.r {
            RecRef::Buf(r) => match r.data().get(b"RG") {
                Some(Value::String(s)) => Some(s.to_vec()),
                _ => None,
            },
            RecRef::Raw(_) => {
                let aux = self.mem.1;
                let i = aux_get(aux, *b"RG").ok().flatten()?;
                // htslib uses the bytes after the type as a string, whatever the type.
                Some(c_str(&aux[i + 1..]).to_vec())
            }
        }
    }
}

struct Ev<'a> {
    src: &'a [u8],
    rec: Rec<'a>,
    depth: u32,
    curr_regex: usize,
    cache: &'a mut Cache,
}

impl Ev<'_> {
    fn at(&self, i: usize) -> u8 {
        self.src.get(i).copied().unwrap_or(0)
    }

    fn starts(&self, i: usize, pat: &[u8]) -> bool {
        self.src.get(i..).is_some_and(|s| s.starts_with(pat))
    }

    fn ws(&self, mut i: usize) -> usize {
        while matches!(self.at(i), b' ' | b'\t') {
            i += 1;
        }
        i
    }

    /// `hts_filter_eval2` + `sam_passes_filter`.
    fn eval(&mut self) -> Result<bool, ()> {
        let mut res = Val::default();
        let mut end = 0;
        self.curr_regex = 0;
        self.depth = 0;
        self.expression(0, &mut end, &mut res)?;
        if self.at(self.ws(end)) != 0 {
            say(&format!(
                "Unable to parse expression at {}",
                String::from_utf8_lossy(self.src)
            ));
            return Err(());
        }
        if res.is_str {
            res.is_true |= res.s.is_some();
            res.d = f64::from(u8::from(res.is_true));
        } else if res.exists() {
            res.is_true |= res.d != 0.0;
        }
        Ok(res.is_true)
    }

    fn expression(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            say("[E::expression] Expression depth too high");
            res.undef();
            return Err(());
        }
        let r = self.and_expr(str, end, res);
        self.depth -= 1;
        r
    }

    // ---- functions -------------------------------------------------------------------------

    fn func_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        let mut ok = false;
        if self.starts(str, b"avg(") {
            self.expression(str + 4, end, res)?;
            if !res.is_str {
                return Err(());
            }
            let v: f64 = res
                .s
                .as_deref()
                .unwrap_or(&[])
                .iter()
                .map(|&b| f64::from(b))
                .sum();
            let l = res.slen();
            res.is_str = false;
            res.d = if l > 0 { v / l as f64 } else { v };
            ok = true;
        } else if self.starts(str, b"default(") {
            self.expression(str + 8, end, res)?;
            if self.at(*end) != b',' {
                return Err(());
            }
            *end += 1;
            let mut val = Val::default();
            self.expression(self.ws(*end), end, &mut val)?;
            ok = true;
            if !res.exists_t() {
                *res = val;
            }
        } else if self.starts(str, b"exists(") {
            self.expression(str + 7, end, res)?;
            ok = true;
            res.is_true = res.exists_t();
            res.d = f64::from(u8::from(res.is_true));
            res.is_str = false;
        } else if self.starts(str, b"exp(") {
            self.expression(str + 4, end, res)?;
            ok = true;
            res.d = res.d.exp();
            res.is_str = false;
            if res.d.is_nan() {
                res.undef();
            }
        } else if self.starts(str, b"length(") {
            self.expression(str + 7, end, res)?;
            if !res.is_str {
                return Err(());
            }
            res.is_str = false;
            res.d = res.slen() as f64;
            ok = true;
        } else if self.starts(str, b"log(") {
            self.expression(str + 4, end, res)?;
            ok = true;
            res.d = res.d.ln();
            res.is_str = false;
            if res.d.is_nan() {
                res.undef();
            }
        } else if self.starts(str, b"min(") || self.starts(str, b"max(") {
            let is_min = self.at(str + 1) == b'i';
            self.expression(str + 4, end, res)?;
            if !res.is_str {
                return Err(());
            }
            let bytes = res.s.as_deref().unwrap_or(&[]);
            let m = if is_min {
                bytes.iter().min()
            } else {
                bytes.iter().max()
            };
            res.d = m.map_or(f64::NAN, |&b| f64::from(b));
            res.is_str = false;
            ok = true;
        } else if self.starts(str, b"pow(") {
            self.expression(str + 4, end, res)?;
            ok = true;
            if self.at(*end) != b',' {
                return Err(());
            }
            *end += 1;
            let mut val = Val::default();
            self.expression(self.ws(*end), end, &mut val)?;
            if !res.exists() || !val.exists() {
                res.undef();
            } else if res.is_str || val.is_str {
                return Err(());
            } else {
                res.d = res.d.powf(val.d);
                res.is_str = false;
            }
            if res.d.is_nan() {
                res.undef();
            }
        } else if self.starts(str, b"sqrt(") {
            self.expression(str + 5, end, res)?;
            ok = true;
            res.d = res.d.sqrt();
            res.is_str = false;
            if res.d.is_nan() {
                res.undef();
            }
        }
        if !ok {
            return Err(());
        }
        let s = self.ws(*end);
        if self.at(s) != b')' {
            say("Missing ')'");
            return Err(());
        }
        *end = s + 1;
        Ok(())
    }

    // ---- grammar ---------------------------------------------------------------------------

    fn simple_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        let str = self.ws(str);
        if self.at(str) == b'(' {
            self.expression(str + 1, end, res)?;
            let s = self.ws(*end);
            if self.at(s) != b')' {
                say("Missing ')'");
                return Err(());
            }
            *end = s + 1;
            return Ok(());
        }

        let (d, e) = self.number(str);
        *end = e;
        if str != e {
            res.is_str = false;
            res.d = d;
            return Ok(());
        }
        if self.at(str) == b'"' {
            res.is_str = true;
            let mut e = str + 1;
            let mut backslash = false;
            while self.at(e) != 0 && self.at(e) != b'"' {
                if self.at(e) == b'\\' {
                    backslash = true;
                    e += 1 + usize::from(self.at(e + 1) != 0);
                } else {
                    e += 1;
                }
            }
            let raw = &self.src[(str + 1).min(self.src.len())..e.min(self.src.len())];
            let mut s = Vec::with_capacity(raw.len());
            if backslash {
                let mut i = 0;
                while i < raw.len() {
                    s.push(raw[i]);
                    if raw[i] == b'\\' {
                        i += 1;
                        let c = raw.get(i).copied().unwrap_or(0);
                        match c {
                            b'"' => *s.last_mut().unwrap() = b'"',
                            b'\\' => *s.last_mut().unwrap() = b'\\',
                            b't' => *s.last_mut().unwrap() = b'\t',
                            b'n' => *s.last_mut().unwrap() = b'\n',
                            b'r' => *s.last_mut().unwrap() = b'\r',
                            _ => s.push(c),
                        }
                    }
                    i += 1;
                }
            } else {
                s.extend_from_slice(raw);
            }
            res.s = Some(s);
            if self.at(e) != b'"' {
                return Err(());
            }
            *end = e + 1;
            return Ok(());
        }
        // Variable, else function.
        if self.lookup(str, end, res).is_ok() {
            return Ok(());
        }
        self.func_expr(str, end, res)
    }

    fn unary_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        let str = self.ws(str);
        let mut err = false;
        match self.at(str) {
            c @ (b'+' | b'-') => {
                self.simple_expr(str + 1, end, res)?;
                if !res.exists() {
                    res.undef();
                } else {
                    err |= res.is_str;
                    if c == b'-' {
                        res.d = -res.d;
                    }
                    res.is_true = res.d != 0.0;
                }
            }
            b'!' => {
                self.unary_expr(str + 1, end, res)?;
                if res.is_true {
                    res.d = 0.0;
                    res.is_true = false;
                } else if !res.exists() {
                    res.is_true = !res.is_true;
                    res.d = f64::from(u8::from(res.is_true));
                } else if res.is_str {
                    res.is_true = res.s.is_none();
                    res.d = f64::from(u8::from(res.is_true));
                } else if is_valid(res.d) {
                    res.d = f64::from(u8::from(res.d as i64 == 0));
                    res.is_true = res.d != 0.0;
                } else {
                    res.undef();
                    err = true;
                }
                res.is_str = false;
            }
            b'~' => {
                self.unary_expr(str + 1, end, res)?;
                if !res.exists() {
                    res.undef();
                } else {
                    err |= res.is_str;
                    if is_valid(res.d) {
                        res.d = !(res.d as i64) as f64;
                        res.is_true = res.d != 0.0;
                    } else {
                        res.undef();
                    }
                }
            }
            _ => self.simple_expr(str, end, res)?,
        }
        if err { Err(()) } else { Ok(()) }
    }

    fn mul_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.unary_expr(str, end, res)?;
        let mut str = *end;
        let mut val = Val::default();
        while self.at(str) != 0 {
            str = self.ws(str);
            let op = self.at(str);
            if matches!(op, b'*' | b'/' | b'%') {
                self.unary_expr(str + 1, end, &mut val)?;
                if !val.exists() || !res.exists() {
                    res.undef();
                } else if val.is_str || res.is_str {
                    return Err(());
                }
            }
            match op {
                b'*' => res.d *= val.d,
                b'/' => res.d /= val.d,
                b'%' => {
                    if is_valid(res.d) && is_valid(val.d) && (val.d as i64) != 0 {
                        res.d = ((res.d as i64).wrapping_rem(val.d as i64)) as f64;
                    } else {
                        res.undef();
                    }
                }
                _ => break,
            }
            res.is_true = res.exists() && res.d != 0.0;
            str = *end;
        }
        Ok(())
    }

    fn add_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.mul_expr(str, end, res)?;
        let mut str = *end;
        let mut val = Val::default();
        while self.at(str) != 0 {
            str = self.ws(str);
            let op = self.at(str);
            let mut undef = false;
            if matches!(op, b'+' | b'-') {
                self.mul_expr(str + 1, end, &mut val)?;
                if !val.exists() || !res.exists() {
                    undef = true;
                } else if val.is_str || res.is_str {
                    return Err(());
                }
            }
            match op {
                b'+' => res.d += val.d,
                b'-' => res.d -= val.d,
                _ => break,
            }
            if undef {
                res.undef();
            } else {
                res.is_true = res.d != 0.0;
            }
            str = *end;
        }
        Ok(())
    }

    /// Shared body of the `&`, `^` and `|` levels.
    fn bit_expr(&mut self, level: u8, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.bit_operand(level, str, end, res)?;
        let mut val = Val::default();
        let mut undef = false;
        loop {
            let s = self.ws(*end);
            let (c, n) = (self.at(s), self.at(s + 1));
            let is_op = match level {
                0 => c == b'|' && n != b'|',
                1 => c == b'^',
                _ => c == b'&' && n != b'&',
            };
            if !is_op {
                break;
            }
            self.bit_operand(level, s + 1, end, &mut val)?;
            if !val.exists() || !res.exists() {
                undef = true;
            } else if res.is_str || val.is_str {
                return Err(());
            } else if is_valid(res.d) && is_valid(val.d) {
                let (a, b) = (res.d as i64, val.d as i64);
                res.d = match level {
                    0 => a | b,
                    1 => a ^ b,
                    _ => a & b,
                } as f64;
                res.is_true = res.d != 0.0;
            } else {
                res.undef();
                return Err(());
            }
        }
        if undef {
            res.undef();
        }
        Ok(())
    }

    /// The next-tighter level of `bit_expr`: or -> xor -> and -> add.
    fn bit_operand(&mut self, level: u8, str: usize, end: &mut usize, res: &mut Val) -> R {
        match level {
            0 | 1 => self.bit_expr(level + 1, str, end, res),
            _ => self.add_expr(str, end, res),
        }
    }

    fn cmp_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.bit_expr(0, str, end, res)?;
        let str = self.ws(*end);
        let (c, n) = (self.at(str), self.at(str + 1));
        let (len, test): (usize, fn(Ordering) -> bool) = match (c, n) {
            (b'>', b'=') => (2, |o| o != Ordering::Less),
            (b'>', _) => (1, |o| o == Ordering::Greater),
            (b'<', b'=') => (2, |o| o != Ordering::Greater),
            (b'<', _) => (1, |o| o == Ordering::Less),
            _ => return Ok(()),
        };
        let mut val = Val::default();
        self.cmp_expr(str + len, end, &mut val)?;
        if !res.exists() || !val.exists() {
            res.undef();
        } else {
            let v = if res.is_str && res.s.is_some() && val.is_str && val.s.is_some() {
                test(res.cstr().cmp(&val.cstr()))
            } else {
                !res.is_str
                    && !val.is_str
                    && match res.d.partial_cmp(&val.d) {
                        Some(o) => test(o),
                        None => false,
                    }
            };
            res.is_true = v;
            res.d = f64::from(u8::from(v));
            res.is_str = false;
        }
        if !val.exists() || !res.exists() {
            res.undef();
        }
        Ok(())
    }

    fn eq_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.cmp_expr(str, end, res)?;
        let str = self.ws(*end);
        let (c, n) = (self.at(str), self.at(str + 1));
        let mut val = Val::default();
        if (c == b'=' && n == b'=') || (c == b'!' && n == b'=') {
            let eq = c == b'=';
            self.eq_expr(str + 2, end, &mut val)?;
            if !res.exists() || !val.exists() {
                res.undef();
            } else {
                let v = if res.is_str {
                    match (res.cstr(), val.cstr()) {
                        (Some(a), Some(b)) => (a == b) == eq,
                        _ => !eq,
                    }
                } else if eq {
                    !res.is_str && !val.is_str && res.d == val.d
                } else {
                    res.is_str != val.is_str || res.d != val.d
                };
                res.is_true = v;
                res.d = f64::from(u8::from(v));
            }
            res.is_str = false;
        } else if (c == b'=' || c == b'!') && n == b'~' {
            self.eq_expr(str + 2, end, &mut val)?;
            if !val.is_str || !res.is_str {
                return Err(());
            }
            if let (Some(pat), Some(text)) = (val.cstr(), res.cstr()) {
                let matched = self.regex_match(pat, text)?;
                let v = matched == (c == b'=');
                res.is_true = v;
                res.d = f64::from(u8::from(v));
                self.curr_regex += 1;
            } else {
                res.is_true = false;
            }
            res.is_str = false;
        } else {
            return Ok(());
        }
        if !val.exists() || !res.exists() {
            res.undef();
        }
        Ok(())
    }

    /// `regcomp` (cached per evaluation position, as in htslib) + `regexec`.
    fn regex_match(&mut self, pat: &[u8], text: &[u8]) -> Result<bool, ()> {
        let idx = self.curr_regex;
        if idx >= self.cache.regexes.len() {
            // Sanity check for known cases that can cause memory exhaustion.
            let mut nquant = 0;
            for &b in pat {
                if matches!(b, b'+' | b'*' | b'?') {
                    nquant += 1;
                    if nquant >= 5 {
                        break;
                    }
                } else if b != b')' {
                    nquant = 0;
                }
            }
            if nquant >= 5 {
                say("Failed regex: Invalid preceding regular expression");
                return Err(());
            }
            let re = posix::compile(pat).map_err(|m| {
                say(&format!("Failed regex: {}", &m[..m.len().min(1024)]));
            })?;
            if idx < MAX_REGEX {
                self.cache.regexes.push(re);
            } else {
                return Ok(re.is_match(text));
            }
        }
        Ok(self.cache.regexes[idx].is_match(text))
    }

    fn and_expr(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        self.eq_expr(str, end, res)?;
        loop {
            let mut val = Val::default();
            let s = self.ws(*end);
            let (c, n) = (self.at(s), self.at(s + 1));
            if c == b'&' && n == b'&' {
                self.eq_expr(s + 2, end, &mut val)?;
                if !res.exists_t() || !val.exists_t() {
                    res.undef();
                    res.d = 0.0;
                } else {
                    let v = res.truthy() && val.truthy();
                    res.is_true = v;
                    res.d = f64::from(u8::from(v));
                    res.is_str = false;
                }
            } else if c == b'|' && n == b'|' {
                self.eq_expr(s + 2, end, &mut val)?;
                if (!res.exists_t() && !val.exists_t())
                    || (!res.exists_t() && !val.truthy())
                    || (!val.exists_t() && !res.truthy())
                {
                    // Neither defined, or one undefined and the other false.
                    res.undef();
                    res.d = 0.0;
                } else {
                    let v = res.truthy() || val.truthy();
                    res.is_true = v;
                    res.d = f64::from(u8::from(v));
                    res.is_str = false;
                }
            } else {
                break;
            }
        }
        Ok(())
    }

    /// `str2dbl` at `str`, cached per position.
    fn number(&mut self, str: usize) -> (f64, usize) {
        if self.cache.nums.len() <= self.src.len() {
            self.cache.nums = vec![None; self.src.len() + 1];
        }
        match self.cache.nums.get(str).copied().flatten() {
            Some(v) => v,
            None => {
                let v = str2dbl(self.src, str);
                if let Some(slot) = self.cache.nums.get_mut(str) {
                    *slot = Some(v);
                }
                v
            }
        }
    }

    /// The symbol named at `str` and where its name ends (`bam_sym_lookup`'s name matching, in its
    /// order); `None` when no symbol starts there.
    fn resolve(&self, str: usize) -> Option<(Sym, usize)> {
        // Most names fail on their first byte: test it before comparing the rest.
        let c0 = self.at(str);
        let q = |name: &[u8]| name[0] == c0 && self.starts(str, name);
        const NAMED: &[(&[u8], Sym)] = &[(b"cigar", Sym::Cigar), (b"endpos", Sym::Endpos)];
        for &(name, sym) in NAMED {
            if q(name) {
                return Some((sym, str + name.len()));
            }
        }
        if q(b"flag") {
            let e = str + 4;
            if self.at(e) != b'.' {
                return Some((Sym::Flag(None), e));
            }
            let e = e + 1;
            const NAMES: &[(&[u8], u16)] = &[
                (b"paired", 0x1),
                (b"proper_pair", 0x2),
                (b"unmap", 0x4),
                (b"munmap", 0x8),
                (b"reverse", 0x10),
                (b"mreverse", 0x20),
                (b"read1", 0x40),
                (b"read2", 0x80),
                (b"secondary", 0x100),
                (b"qcfail", 0x200),
                (b"dup", 0x400),
                (b"supplementary", 0x800),
            ];
            for &(name, bit) in NAMES {
                if self.starts(e, name) {
                    return Some((Sym::Flag(Some(bit)), e + name.len()));
                }
            }
            say("[E::bam_sym_lookup] Unrecognised flag string");
            return None;
        }
        const REST: &[(&[u8], Sym)] = &[
            (b"hclen", Sym::Hclen),
            (b"library", Sym::Library),
            (b"mapq", Sym::Mapq),
            (b"mpos", Sym::Mpos),
            (b"mrname", Sym::Mrname),
            (b"mrefid", Sym::Mrefid),
            (b"ncigar", Sym::Ncigar),
            (b"pos", Sym::Pos),
            (b"pnext", Sym::Pnext),
            (b"qlen", Sym::Qlen),
            (b"qname", Sym::Qname),
            (b"qual", Sym::Qual),
            (b"rlen", Sym::Rlen),
            (b"rname", Sym::Rname),
            (b"rnext", Sym::Rnext),
            (b"refid", Sym::Refid),
            (b"seq", Sym::Seq),
            (b"sclen", Sym::Sclen),
            (b"tlen", Sym::Tlen),
        ];
        for &(name, sym) in REST {
            if q(name) {
                return Some((sym, str + name.len()));
            }
        }
        if c0 == b'[' && self.at(str + 1) != 0 && self.at(str + 2) != 0 && self.at(str + 3) == b']'
        {
            return Some((Sym::Aux(self.at(str + 1), self.at(str + 2)), str + 4));
        }
        None
    }

    // ---- symbols (htslib sam.c `bam_sym_lookup`) -------------------------------------------

    fn lookup(&mut self, str: usize, end: &mut usize, res: &mut Val) -> R {
        res.is_str = false;
        if self.cache.syms.len() <= self.src.len() {
            self.cache.syms = vec![None; self.src.len() + 1];
        }
        let found = match self.cache.syms.get(str).copied().flatten() {
            Some(f) => f,
            None => {
                let f = self.resolve(str);
                if let Some(slot) = self.cache.syms.get_mut(str) {
                    *slot = Some(f);
                }
                f
            }
        };
        let Some((sym, e)) = found else {
            return Err(());
        };
        *end = e;
        let r = &self.rec;
        let num = |res: &mut Val, d: f64| {
            res.d = d;
            Ok(())
        };
        let ref_name = |id: i64| -> Vec<u8> {
            usize::try_from(id)
                .ok()
                .and_then(|i| self.rec.h.parsed().reference_sequences().get_index(i))
                .map_or_else(|| b"*".to_vec(), |(n, _)| n.to_vec())
        };
        match sym {
            Sym::Cigar => {
                let ops = r.ops();
                let mut s = Vec::new();
                if ops.is_empty() {
                    s.push(b'*');
                } else {
                    for &(k, l) in &ops {
                        s.extend_from_slice(l.to_string().as_bytes());
                        s.push(op_char(k));
                    }
                }
                res.set_str(s);
                Ok(())
            }
            Sym::Endpos => {
                let mut span = if r.flag() & 0x4 != 0 {
                    0
                } else {
                    rlen(&r.ops())
                };
                if span == 0 {
                    span = 1;
                }
                num(res, (r.start0() + span) as f64)
            }
            Sym::Flag(None) => num(res, f64::from(r.flag())),
            Sym::Flag(Some(bit)) => num(res, f64::from(r.flag() & bit)),
            Sym::Hclen => {
                let ops = r.ops();
                let mut h = 0;
                if let Some(&(BAM_CHARD_CLIP, l)) = ops.first() {
                    h = l;
                }
                if ops.len() > 1
                    && let Some(&(BAM_CHARD_CLIP, l)) = ops.last()
                {
                    h += l;
                }
                num(res, h as f64)
            }
            Sym::Library => {
                res.set_str(self.library());
                Ok(())
            }
            Sym::Mapq => num(res, f64::from(r.mapq())),
            Sym::Mpos | Sym::Pnext => num(res, (r.mstart0() + 1) as f64),
            Sym::Mrname | Sym::Rnext => {
                res.set_str(ref_name(r.mtid()));
                Ok(())
            }
            Sym::Mrefid => num(res, r.mtid() as f64),
            Sym::Ncigar => num(res, r.ops().len() as f64),
            Sym::Pos => num(res, (r.start0() + 1) as f64),
            Sym::Qlen => num(res, qlen(&r.ops()) as f64),
            Sym::Qname => {
                res.set_str(r.qname());
                Ok(())
            }
            Sym::Qual => {
                res.set_str(r.qual());
                Ok(())
            }
            Sym::Rlen => num(res, rlen(&r.ops()) as f64),
            Sym::Rname => {
                res.set_str(ref_name(r.tid()));
                Ok(())
            }
            Sym::Refid => num(res, r.tid() as f64),
            Sym::Seq => {
                res.set_str(r.seq());
                Ok(())
            }
            Sym::Sclen => num(res, sclen(&r.ops()) as f64),
            Sym::Tlen => num(res, f64::from(r.tlen())),
            Sym::Aux(a, b) => self.aux(a, b, res),
        }
    }

    fn aux(&self, a: u8, b: u8, res: &mut Val) -> R {
        let Some(v) = self.rec.aux([a, b]) else {
            // Absent tags are false strings (and `bam_aux_get` leaves errno ENOENT behind).
            STALE_ENOENT.store(true, std::sync::atomic::Ordering::Relaxed);
            res.is_str = true;
            if let Some(s) = &mut res.s {
                s.clear();
            }
            res.d = 0.0;
            res.is_true = false;
            return Ok(());
        };
        res.is_true = true;
        match v {
            AuxVal::Str(s) => res.set_str(s),
            AuxVal::Num(d) => (res.is_str, res.d) = (false, d),
            // Array types: "not yet supported by filters".
            AuxVal::Unsupported(t) => {
                say(&format!(
                    "[E::bam_sym_lookup] Aux type '{} not yet supported by filters",
                    t as char
                ));
                return Err(());
            }
        }
        Ok(())
    }

    /// htslib `bam_get_library`: LB of the @RG line whose ID is the record's RG tag.
    fn library(&self) -> Vec<u8> {
        let Some(rg) = self.rec.read_group() else {
            return Vec::new();
        };
        for line in self.rec.h.text().split(|&b| b == b'\n') {
            if !line.starts_with(b"@RG\t") {
                continue;
            }
            if crate::header::line_tag(line, b"ID") == Some(rg.as_slice()) {
                return crate::header::line_tag(line, b"LB")
                    .map_or_else(Vec::new, |lb| lb[..lb.len().min(1023)].to_vec());
            }
        }
        Vec::new()
    }
}

/// `BAM_CIGAR_STR` (op codes 10-15 print as `?`).
fn op_char(k: u32) -> u8 {
    b"MIDNSHP=XB??????"[(k & 0xf) as usize]
}

/// `bam_cigar_type` bits: 1 consumes query, 2 consumes reference.
fn cigar_type(k: u32) -> u32 {
    (0x3C1A7 >> ((k & 0xf) << 1)) & 3
}

fn qlen(ops: &[(u32, i64)]) -> i64 {
    ops.iter()
        .filter(|(k, _)| cigar_type(*k) & 1 != 0)
        .map(|&(_, l)| l)
        .sum()
}

fn rlen(ops: &[(u32, i64)]) -> i64 {
    ops.iter()
        .filter(|(k, _)| cigar_type(*k) & 2 != 0)
        .map(|&(_, l)| l)
        .sum()
}

/// htslib `sclen`: soft clips, possibly inside hard clips, at both ends.
fn sclen(ops: &[(u32, i64)]) -> i64 {
    let n = ops.len() as i64;
    let mut sc = 0;
    let mut left = 0;
    if n > 0 && ops[0].0 == BAM_CSOFT_CLIP {
        sc += ops[0].1;
    } else if n > 1 && ops[0].0 == BAM_CHARD_CLIP && ops[1].0 == BAM_CSOFT_CLIP {
        left = 1;
        sc += ops[1].1;
    }
    if n - 1 > left && ops[(n - 1) as usize].0 == BAM_CSOFT_CLIP {
        sc += ops[(n - 1) as usize].1;
    } else if n - 2 > left
        && ops[(n - 1) as usize].0 == BAM_CHARD_CLIP
        && ops[(n - 2) as usize].0 == BAM_CSOFT_CLIP
    {
        sc += ops[(n - 2) as usize].1;
    }
    sc
}

/// htslib stores bases as 4-bit codes and prints them from "=ACMGRSVTWYHKDBN".
fn nt16_char(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        c @ (b'=' | b'A' | b'C' | b'M' | b'G' | b'R' | b'S' | b'V' | b'T' | b'W' | b'Y' | b'H'
        | b'K' | b'D' | b'B' | b'N') => c,
        _ => b'N',
    }
}

// ---- number parsing (htslib `hts_str2dbl`, which agrees with C `strtod`) --------------------

/// Returns the parsed value and the end offset; `end == start` when nothing could be parsed.
fn str2dbl(s: &[u8], start: usize) -> (f64, usize) {
    let at = |i: usize| s.get(i).copied().unwrap_or(0);
    let is_space = |b: u8| matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r');
    let mut i = start;
    while is_space(at(i)) {
        i += 1;
    }
    let mut neg = false;
    if at(i) == b'-' || at(i) == b'+' {
        neg = at(i) == b'-';
        i += 1;
    }
    let fail = (0.0, start);
    let sign = |d: f64| if neg { -d } else { d };

    // inf / infinity / nan
    // Case-insensitive match of `pat` at `j` (no allocation: this runs for every token).
    let lower = |j: usize, pat: &[u8]| -> bool {
        pat.iter()
            .enumerate()
            .all(|(k, &p)| at(j + k).to_ascii_lowercase() == p)
    };
    if lower(i, b"inf") {
        let e = if lower(i, b"infinity") { i + 8 } else { i + 3 };
        return (sign(f64::INFINITY), e);
    }
    if lower(i, b"nan") {
        let mut e = i + 3;
        if at(e) == b'(' {
            let mut j = e + 1;
            while at(j).is_ascii_alphanumeric() || at(j) == b'_' {
                j += 1;
            }
            if at(j) == b')' {
                e = j + 1;
            }
        }
        return (sign(f64::NAN), e);
    }

    // hexadecimal
    if at(i) == b'0' && matches!(at(i + 1), b'x' | b'X') {
        let mut j = i + 2;
        let mut mant = 0f64;
        let mut digits = 0;
        let mut exp = 0i32;
        while let Some(v) = (at(j) as char).to_digit(16) {
            mant = mant * 16.0 + f64::from(v);
            digits += 1;
            j += 1;
        }
        if at(j) == b'.' {
            let mut k = j + 1;
            let mut fd = 0;
            let mut m2 = mant;
            let mut e2 = 0;
            while let Some(v) = (at(k) as char).to_digit(16) {
                m2 = m2 * 16.0 + f64::from(v);
                e2 -= 4;
                fd += 1;
                k += 1;
            }
            if digits + fd > 0 {
                mant = m2;
                exp = e2;
                digits += fd;
                j = k;
            }
        }
        if digits == 0 {
            // Just the "0" of "0x".
            return (sign(0.0), i + 1);
        }
        if matches!(at(j), b'p' | b'P') {
            let mut k = j + 1;
            let mut eneg = false;
            if at(k) == b'-' || at(k) == b'+' {
                eneg = at(k) == b'-';
                k += 1;
            }
            if at(k).is_ascii_digit() {
                let mut e: i32 = 0;
                while at(k).is_ascii_digit() {
                    e = e.saturating_mul(10).saturating_add(i32::from(at(k) - b'0'));
                    k += 1;
                }
                exp += if eneg { -e } else { e };
                j = k;
            }
        }
        return (sign(mant * 2f64.powi(exp)), j);
    }

    // decimal
    let num_start = i;
    let mut digits = 0;
    while at(i).is_ascii_digit() {
        i += 1;
        digits += 1;
    }
    if at(i) == b'.' {
        let mut k = i + 1;
        let mut fd = 0;
        while at(k).is_ascii_digit() {
            k += 1;
            fd += 1;
        }
        if digits + fd > 0 {
            i = k;
            digits += fd;
        }
    }
    if digits == 0 {
        return fail;
    }
    if matches!(at(i), b'e' | b'E') {
        let mut k = i + 1;
        if at(k) == b'-' || at(k) == b'+' {
            k += 1;
        }
        if at(k).is_ascii_digit() {
            while at(k).is_ascii_digit() {
                k += 1;
            }
            i = k;
        }
    }
    let text = std::str::from_utf8(&s[num_start..i]).unwrap_or("0");
    let d: f64 = text.parse().unwrap_or(0.0);
    (sign(d), i)
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::record::Flags;
    use noodles::sam::alignment::record::cigar::Op;
    use noodles::sam::alignment::record::data::field::Tag;

    fn header() -> Header {
        Header::from_text(
            b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:500\n@RG\tID:g1\tLB:libA\n"
                .to_vec(),
        )
        .unwrap()
    }

    fn record() -> RecordBuf {
        use noodles::core::Position;
        use noodles::sam::alignment::record::MappingQuality;
        RecordBuf::builder()
            .set_name("read1")
            .set_flags(Flags::from(0x63))
            .set_reference_sequence_id(1)
            .set_alignment_start(Position::new(100).unwrap())
            .set_mapping_quality(MappingQuality::new(30).unwrap())
            .set_cigar(
                [
                    Op::new(Kind::SoftClip, 2),
                    Op::new(Kind::Match, 6),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Match, 2),
                ]
                .into_iter()
                .collect(),
            )
            .set_sequence(b"acgtNNACGT".as_slice().into())
            .set_quality_scores(vec![10u8, 20, 30, 0, 5, 6, 7, 8, 9, 40].into())
            .set_data(
                [
                    (Tag::from(*b"NM"), Value::from(3i32)),
                    (Tag::from(*b"XF"), Value::Float(1.5)),
                    (Tag::from(*b"XZ"), Value::String("hello".into())),
                    (Tag::from(*b"RG"), Value::String("g1".into())),
                ]
                .into_iter()
                .collect(),
            )
            .build()
    }

    fn run(expr: &str) -> Result<bool, ExprError> {
        Filter::compile(expr).unwrap().passes(&header(), &record())
    }

    fn t(expr: &str) {
        assert!(run(expr).unwrap(), "{expr}");
    }

    fn f(expr: &str) {
        assert!(!run(expr).unwrap(), "{expr}");
    }

    fn e(expr: &str) {
        assert!(run(expr).is_err(), "{expr} should be an error");
    }

    #[test]
    fn arithmetic_and_precedence() {
        t("1+2*3 == 7");
        t("(1+2)*3 == 9");
        t("7 % 4 == 3");
        t("7 / 2 == 3.5");
        t("-3 + 5 == 2");
        t("--3 == 3");
        t("1 | 2 ^ 3 & 1 == 3");
        t("~0 == -1");
        t("!0");
        f("!5");
        t("0x10 == 16");
        t("1e2 == 100");
        e("");
        e("1 +");
        e("1 2");
        e("(1");
    }

    #[test]
    fn symbols() {
        t("flag == 99 && mapq == 30 && pos == 100 && rname == \"chr2\"");
        t("flag.paired && flag.proper_pair && !flag.unmap");
        t("flag.reverse == 0 && flag.mreverse == 32");
        e("flag.bogus");
        t("cigar == \"2S6M2D2M\"");
        t("sclen == 2 && hclen == 0 && rlen == 10 && qlen == 10 && ncigar == 4");
        t("endpos == 109");
        t("library == \"libA\"");
        t("seq == \"ACGTNNACGT\"");
        t("length(qual) == 10 && min(qual) == 0 && max(qual) == 40");
        t("qname == \"read1\" && rnext == \"*\" && pnext == 0 && tlen == 0");
    }

    #[test]
    fn tags() {
        t("[NM] == 3 && [XF] == 1.5 && [XZ] == \"hello\"");
        t("[XZ] =~ \"^h.*o$\" && [XZ] !~ \"^x\"");
        f("[ZZ] == 1");
        f("[ZZ] != 1");
        t("![ZZ]");
        t("exists([NM]) && !exists([ZZ])");
        t("default([ZZ], 5) == 5 && default([NM], 5) == 3");
        t("[ZZ] || [NM]");
        f("[ZZ] && [NM]");
        e("[NM");
    }

    #[test]
    fn functions() {
        t("length(\"abc\") == 3 && min(\"abc\") == 97 && max(\"abc\") == 99");
        t("sqrt(16) == 4 && pow(2, 10) == 1024 && exp(0) == 1 && log(1) == 0");
        f("sqrt(-1)");
        e("length(3)");
        e("length (\"a\")");
        e("default([NM] , 1)");
    }

    #[test]
    fn strings() {
        t("\"a\\tb\" == \"a\\x\" || length(\"a\\tb\") == 3");
        t("\"abc\" < \"abd\" && \"b\" > \"a\" && \"a\" <= \"a\" && \"a\" >= \"a\"");
        f("\"a\" == 1");
        t("\"a\" != 1");
        e("\"abc");
        e("1 + \"a\"");
        e("\"a\" =~ 1");
    }

    #[test]
    fn str2dbl_forms() {
        assert_eq!(str2dbl(b"12.5x", 0), (12.5, 4));
        assert_eq!(str2dbl(b"abc", 0).1, 0);
        assert_eq!(str2dbl(b"1e", 0), (1.0, 1));
        assert_eq!(str2dbl(b".5", 0), (0.5, 2));
        assert_eq!(str2dbl(b"0x1F", 0), (31.0, 4));
        assert_eq!(str2dbl(b"-", 0).1, 0);
    }
}
