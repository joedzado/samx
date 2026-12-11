//! The consensus callers of samtools 1.25 `bam_consensus.c`: the Gap5-derived Bayesian model
//! (`consensus_init`, `calculate_consensus_gap5`, `calculate_consensus_gap5m`), its per-read
//! preparation (`nm_init`, `homopoly_qual_fix`) and the simple frequency counter
//! (`calculate_consensus_simple`).
//!
//! The output is compared byte for byte, so the arithmetic is samtools' own: the same operations
//! in the same order and the same C conversions (`double` to `int` and to `uint8_t` truncate as
//! x86-64 `cvttsd2si` does, NaN and overflow giving `INT_MIN`). The probability tables keep the
//! memory layout of samtools' `cons_probs` struct, so an index past an array (base qualities
//! above 100) reads the neighbouring array as the C code does.

use super::plp::{I_NM, I_NM_IN, I_Q0_FF, I_REF_SKIP, Item, Read};
use super::tab::{MQUAL_POW_1M, Q2P};
use samx_core::pileup::bam::Bam;

pub const MODE_SIMPLE: i32 = 0;
pub const MODE_BAYES_116: i32 = 1;
pub const MODE_RECALL: i32 = 2;
pub const MODE_PRECISE: i32 = 3;
pub const MODE_MIXED: i32 = 4;

const CONS_MQUAL: i32 = 16;

const TENLOG2OVERLOG10: f64 = 3.0103;

/// C `(int) x` for a `double` on x86-64 (`cvttsd2si`): truncation, `INT_MIN` for NaN and values
/// out of range.
#[inline]
pub fn d2i(x: f64) -> i32 {
    #[cfg(target_arch = "x86_64")]
    {
        // The instruction itself (SSE2 is baseline on x86-64): INT_MIN for NaN and out of range.
        use std::arch::x86_64::{_mm_cvttsd_si32, _mm_set_sd};
        // SAFETY: SSE2 is part of every x86-64 target.
        unsafe { _mm_cvttsd_si32(_mm_set_sd(x)) }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        if x > -2147483649.0 && x < 2147483648.0 {
            x as i32
        } else {
            i32::MIN
        }
    }
}

/// C `(uint8_t) x` for a `double` (gcc: `cvttsd2si` to 32 bits, low byte).
#[inline]
pub fn d2u8(x: f64) -> u8 {
    d2i(x) as u8
}

/// `qcal_t`: three `int[101]` arrays, one after another (an index past one array reads the next).
#[derive(Clone)]
pub struct Qcal(pub [i32; 303]);

impl Qcal {
    pub const S: usize = 0;
    pub const U: usize = 101;
    pub const O: usize = 202;
    pub fn get(&self, map: usize, i: i64) -> i32 {
        self.0.get((map as i64 + i) as usize).copied().unwrap_or(0)
    }
    pub fn set(&mut self, map: usize, i: i64, v: i32) {
        if let Some(x) = usize::try_from(map as i64 + i)
            .ok()
            .and_then(|k| self.0.get_mut(k))
        {
            *x = v;
        }
    }
}

const QCAL_FLAT: [i32; 100] = {
    let mut a = [0i32; 100];
    let mut i = 0;
    while i < 100 {
        a[i] = i as i32;
        i += 1;
    }
    a
};

#[rustfmt::skip]
const QCAL_HIFI: [[i32; 100]; 3] = [
    [10, 11, 11, 12, 13, 14, 15, 16, 18, 19, 20, 21, 22, 23, 24, 25, 27, 28, 29, 30,
     31, 32, 33, 33, 34, 35, 36, 36, 37, 38, 38, 39, 39, 40, 40, 41, 41, 41, 41, 42,
     42, 42, 42, 43, 43, 43, 43, 43, 43, 43, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44,
     44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44,
     44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44, 44],
    [ 4,  4,  4,  4,  5,  6,  6,  7,  8,  9, 10, 11, 11, 12, 13, 14, 15, 15, 16, 17,
     18, 19, 19, 20, 20, 21, 22, 23, 23, 24, 25, 25, 25, 26, 26, 26, 27, 27, 28, 28,
     28, 28, 27, 27, 27, 28, 28, 28, 28, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27,
     27, 27, 26, 26, 25, 26, 26, 27, 27, 27, 26, 26, 26, 26, 26, 26, 26, 26, 27, 27,
     28, 29, 28, 28, 28, 27, 27, 27, 27, 27, 27, 28, 28, 30, 30, 30, 30, 30, 30, 30],
    [ 8,  8,  8,  8,  9, 10, 11, 12, 13, 14, 15, 15, 16, 17, 18, 19, 19, 20, 20, 21,
     21, 22, 22, 23, 23, 23, 24, 24, 24, 25, 25, 25, 25, 25, 25, 26, 26, 26, 26, 27,
     27, 27, 27, 27, 27, 28, 28, 28, 28, 28, 29, 29, 29, 29, 29, 29, 30, 30, 30, 30,
     30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30,
     30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30, 30],
];

#[rustfmt::skip]
const QCAL_HISEQ: [[i32; 100]; 3] = [
    [ 2,  2,  2,  3,  3,  4,  5,  5,  6,  7,  8,  9, 10, 11, 11, 12, 13, 14, 15, 16,
     17, 17, 18, 19, 20, 21, 22, 22, 23, 24, 25, 26, 27, 28, 28, 29, 30, 31, 32, 33,
     34, 34, 35, 36, 37, 38, 39, 39, 40, 41, 42, 43, 44, 45, 45, 46, 47, 48, 49, 50,
     51, 51, 52, 53, 54, 55, 56, 56, 57, 58, 59, 60, 61, 62, 62, 63, 64, 65, 66, 67,
     68, 68, 69, 70, 71, 72, 73, 73, 74, 75, 76, 77, 78, 79, 79, 80, 81, 82, 83, 84],
    [ 1,  2,  3,  4,  5,  7,  8,  9, 10, 11, 13, 14, 15, 16, 17, 19, 20, 21, 22, 23,
     25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 37, 38, 39, 40, 41, 43, 44, 45, 46, 47,
     49, 50, 51, 52, 53, 55, 56, 57, 58, 59, 61, 62, 63, 64, 65, 67, 68, 69, 70, 71,
     73, 74, 75, 76, 77, 79, 80, 81, 82, 83, 85, 86, 87, 88, 89, 91, 92, 93, 94, 95,
     97, 98, 99, 100, 101, 103, 104, 105, 106, 107, 109, 110, 111, 112, 113, 115, 116, 117, 118, 119],
    [ 1,  2,  3,  4,  5,  7,  8,  9, 10, 11, 13, 14, 15, 16, 17, 19, 20, 21, 22, 23,
     25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 37, 38, 39, 40, 41, 43, 44, 45, 46, 47,
     49, 50, 51, 52, 53, 55, 56, 57, 58, 59, 61, 62, 63, 64, 65, 67, 68, 69, 70, 71,
     73, 74, 75, 76, 77, 79, 80, 81, 82, 83, 85, 86, 87, 88, 89, 91, 92, 93, 94, 95,
     97, 98, 99, 100, 101, 103, 104, 105, 106, 107, 109, 110, 111, 112, 113, 115, 116, 117, 118, 119],
];

#[rustfmt::skip]
const QCAL_ONT_SUP: [[i32; 100]; 3] = [
    [ 0,  2,  2,  2,  3,  4,  4,  5,  6,  7,  7,  8,  9, 12, 13, 14, 15, 15, 16, 17,
     18, 19, 20, 22, 24, 25, 26, 27, 28, 29, 30, 31, 33, 34, 36, 37, 38, 38, 39, 39,
     40, 40, 40, 40, 40, 40, 40, 41, 40, 40, 41, 41, 40, 40, 40, 40, 41, 40, 40, 40,
     40, 41, 41, 40, 40, 41, 40, 40, 39, 41, 40, 41, 40, 40, 41, 41, 41, 40, 40, 40,
     40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40],
    [ 0,  2,  2,  2,  3,  4,  5,  6,  7,  8,  8,  9,  9, 10, 10, 10, 11, 12, 12, 13,
     13, 13, 14, 14, 15, 16, 16, 17, 18, 18, 19, 19, 20, 21, 22, 23, 24, 25, 25, 25,
     25, 25, 25, 25, 25, 25, 26, 26, 26, 26, 26, 26, 26, 26, 27, 27, 27, 27, 27, 27,
     27, 27, 27, 27, 27, 27, 27, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28,
     28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28],
    [ 0,  4,  6,  6,  6,  7,  7,  8,  9,  9,  9, 10, 10, 11, 11, 12, 12, 13, 13, 14,
     15, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22, 22, 23, 23, 24, 24,
     24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24,
     24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24,
     24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24, 24],
];

#[rustfmt::skip]
const QCAL_ULTIMA: [[i32; 100]; 3] = [
    [ 2,  2,  3,  4,  5,  6,  6,  7,  8,  9, 10, 10, 11, 12, 13, 14, 14, 15, 16, 17,
     18, 18, 19, 21, 22, 23, 23, 24, 25, 26, 27, 27, 28, 29, 30, 31, 31, 32, 33, 34,
     35, 35, 36, 37, 38, 39, 39, 40, 42, 43, 44, 44, 45, 46, 47, 48, 48, 49, 50, 51,
     52, 52, 53, 54, 55, 56, 56, 57, 58, 59, 60, 60, 61, 63, 64, 65, 65, 66, 67, 68,
     69, 69, 70, 71, 72, 73, 73, 74, 75, 76, 77, 77, 78, 79, 80, 81, 81, 82, 84, 85],
    [ 1,  1,  2,  2,  3,  3,  4,  4,  4,  4,  5,  5,  6,  6,  7,  7,  8,  8,  9, 10,
     10, 10, 11, 12, 13, 13, 13, 14, 15, 16, 16, 16, 17, 18, 18, 19, 19, 20, 20, 21,
     21, 22, 22, 22, 22, 23, 23, 24, 24, 25, 25, 25, 25, 25, 25, 25, 26, 26, 26, 26,
     26, 26, 27, 27, 27, 27, 27, 27, 27, 27, 27, 28, 28, 28, 28, 28, 28, 28, 28, 28,
     28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28],
    [ 1,  1,  2,  2,  3,  3,  4,  4,  4,  4,  5,  5,  6,  6,  7,  7,  8,  8,  9, 10,
     10, 10, 11, 12, 13, 13, 13, 14, 15, 16, 16, 16, 17, 18, 18, 19, 19, 20, 20, 21,
     21, 22, 22, 22, 22, 23, 23, 24, 24, 25, 25, 25, 25, 25, 25, 25, 26, 26, 26, 26,
     26, 26, 27, 27, 27, 27, 27, 27, 27, 27, 27, 28, 28, 28, 28, 28, 28, 28, 28, 28,
     28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28, 28],
];

pub const QCAL_ID_FLAT: i32 = 0;
pub const QCAL_ID_HIFI: i32 = 1;
pub const QCAL_ID_HISEQ: i32 = 2;
pub const QCAL_ID_ONT_SUP: i32 = 3;
pub const QCAL_ID_ONT_DUP: i32 = 4;
pub const QCAL_ID_ULTIMA: i32 = 5;

/// `set_qcal`: samtools' static tables have 100 initialisers per 101-entry array, so entry 100
/// of each map is 0.
pub fn set_qcal(id: i32) -> Qcal {
    let maps: [[i32; 100]; 3] = match id {
        QCAL_ID_HIFI | QCAL_ID_ONT_DUP => QCAL_HIFI,
        QCAL_ID_HISEQ => QCAL_HISEQ,
        QCAL_ID_ONT_SUP => QCAL_ONT_SUP,
        QCAL_ID_ULTIMA => QCAL_ULTIMA,
        _ => [QCAL_FLAT, QCAL_FLAT, QCAL_FLAT],
    };
    let mut q = Qcal([0; 303]);
    for (m, map) in maps.iter().enumerate() {
        q.0[m * 101..m * 101 + 100].copy_from_slice(map);
    }
    q
}

/// `sscanf(line, "QUAL %d %d %d %d", ...)`: the four values, or `None` unless all four convert.
fn scan_qual_line(s: &[u8]) -> Option<[i32; 4]> {
    let is_space = |b: u8| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let s = s.split(|&b| b == 0).next().unwrap_or(&[]);
    let mut i = 0;
    while i < s.len() && is_space(s[i]) {
        i += 1;
    }
    if !s[i..].starts_with(b"QUAL") {
        return None;
    }
    i += 4;
    let mut out = [0i32; 4];
    for v in &mut out {
        while i < s.len() && is_space(s[i]) {
            i += 1;
        }
        let st = i;
        let mut neg = false;
        if i < s.len() && (s[i] == b'+' || s[i] == b'-') {
            neg = s[i] == b'-';
            i += 1;
        }
        let ds = i;
        let mut acc: i64 = 0;
        let mut over = false;
        while i < s.len() && s[i].is_ascii_digit() {
            match acc
                .checked_mul(10)
                .and_then(|x| x.checked_add(i64::from(s[i] - b'0')))
            {
                Some(x) => acc = x,
                None => over = true,
            }
            i += 1;
        }
        if i == ds {
            let _ = st;
            return None;
        }
        // glibc scanf converts with strtol and stores the low 32 bits.
        let l = if over {
            if neg { i64::MIN } else { i64::MAX }
        } else if neg {
            -acc
        } else {
            acc
        };
        *v = l as i32;
    }
    Some(out)
}

/// `load_qcal`: `None` where samtools returns a negative value.
pub fn load_qcal(q: &mut Qcal, name: &str) -> Option<()> {
    match name {
        ":hifi" => {
            *q = set_qcal(QCAL_ID_HIFI);
            return Some(());
        }
        ":hiseq" => {
            *q = set_qcal(QCAL_ID_HISEQ);
            return Some(());
        }
        ":r10.4_sup" => {
            *q = set_qcal(QCAL_ID_ONT_SUP);
            return Some(());
        }
        ":r10.4_dup" => {
            *q = set_qcal(QCAL_ID_ONT_DUP);
            return Some(());
        }
        ":ultima" => {
            *q = set_qcal(QCAL_ID_ULTIMA);
            return Some(());
        }
        _ => {}
    }
    for i in 0..101 {
        q.0[i] = i as i32;
        q.0[101 + i] = i as i32;
        q.0[202 + i] = i as i32;
    }
    if name == ":flat" {
        return Some(());
    }
    let data = if name == "-" {
        let mut v = Vec::new();
        std::io::Read::read_to_end(&mut std::io::stdin(), &mut v).ok()?;
        v
    } else {
        samx_core::io::read_file(name).ok()?
    };
    let mut max: i64 = 0;
    let mut last_qual: i64 = 0;
    let mut rest: &[u8] = &data;
    while !rest.is_empty() {
        let n = rest.iter().position(|&b| b == b'\n');
        let mut line = match n {
            Some(p) => &rest[..p],
            None => rest,
        };
        rest = match n {
            Some(p) => &rest[p + 1..],
            None => &[],
        };
        if n.is_some()
            && let Some(l) = line.strip_suffix(b"\r")
        {
            line = l;
        }
        if line.first() == Some(&b'#') {
            continue;
        }
        let [v, s, u, o] = scan_qual_line(line)?;
        let v = i64::from(v);
        while v > last_qual {
            let (a, b, c) = (
                q.get(Qcal::S, last_qual),
                q.get(Qcal::U, last_qual),
                q.get(Qcal::O, last_qual),
            );
            q.set(Qcal::S, last_qual + 1, a);
            q.set(Qcal::U, last_qual + 1, b);
            q.set(Qcal::O, last_qual + 1, c);
            last_qual += 1;
        }
        if (0..100).contains(&v) {
            q.set(Qcal::S, v, s);
            q.set(Qcal::U, v, u);
            q.set(Qcal::O, v, o);
        }
        if v < max {
            eprintln!("Qual calibration file is not in ascending order");
            return None;
        }
        max = v;
    }
    let mut i = max + 1;
    while i < 101 {
        let (a, b, c) = (
            q.get(Qcal::S, max),
            q.get(Qcal::U, max),
            q.get(Qcal::O, max),
        );
        q.set(Qcal::S, i, a);
        q.set(Qcal::U, i, b);
        q.set(Qcal::O, i, c);
        i += 1;
    }
    Some(())
}

/// `cons_probs` as laid out in memory (16-byte aligned arrays): 960 doubles.
#[derive(Clone)]
pub struct ConsProbs {
    v: Box<[f64; 960]>,
    /// Per quality `q` (0..256): `at(P_XX, q)`, `at(P_MM, q) - xx` and `at(P_XM, q) - xx`.
    q1: Box<[[f64; 3]; 256]>,
    /// Per `qual2` (0..256): `at` of P_OO, P_OM, P_OX, P_UU, P_UM and P_MM2.
    q2: Box<[[f64; 6]; 256]>,
}

const PRIOR: usize = 0;
const LPRIOR15: usize = 26;
const P_MM: usize = 42;
const P_XX: usize = 42 + 102;
const P_XM: usize = 42 + 2 * 102;
const P_OX: usize = 42 + 3 * 102;
const P_OM: usize = 42 + 4 * 102;
const P_OO: usize = 42 + 5 * 102;
const P_UU: usize = 42 + 6 * 102;
const P_UM: usize = 42 + 7 * 102;
const P_MM2: usize = 42 + 8 * 102;
const POLY_MUL: usize = 959;

impl ConsProbs {
    #[inline]
    fn at(&self, arr: usize, i: i64) -> f64 {
        // A negative index wraps to a huge usize, which `get` rejects.
        self.v
            .get((arr as i64 + i) as usize)
            .copied()
            .unwrap_or(0.0)
    }
}

/// The exp/log tables of `consensus_init` (`e_tab`, `e_tab2`; `e_log` is unused).
pub struct ETab {
    e_tab: Vec<f64>,
    e_tab2: Vec<f64>,
    /// `q2p[i]` for every 8-bit quality (see [`q2p`]).
    q2p: [f64; 256],
}

impl ETab {
    pub fn new() -> ETab {
        let mut e_tab = vec![0.0; 1002];
        let mut e_tab2 = vec![0.0; 1002];
        for i in -500i32..=500 {
            e_tab[(i + 500) as usize] = f64::from(i).exp();
        }
        for i in -500i32..=500 {
            e_tab2[(i + 500) as usize] = (f64::from(i) / 10.).exp();
        }
        ETab {
            e_tab,
            e_tab2,
            q2p: std::array::from_fn(q2p),
        }
    }

    /// `fast_exp`
    #[inline]
    fn fast_exp(&self, mut y: f64) -> f64 {
        if (-50.0..=50.0).contains(&y) {
            return idx(&self.e_tab2, d2i(y * 10.0));
        }
        y = y.clamp(-500.0, 500.0);
        idx(&self.e_tab, d2i(y))
    }
}

impl Default for ETab {
    fn default() -> Self {
        Self::new()
    }
}

#[inline]
fn idx(t: &[f64], i: i32) -> f64 {
    t.get((i64::from(i) + 500) as usize).copied().unwrap_or(0.0)
}

/// libm `pow(10, x)`, kept a call to `pow` (no `exp10` rewrite of a constant base).
#[inline]
fn pow10(x: f64) -> f64 {
    std::hint::black_box(10.0f64).powf(x)
}

/// `consensus_init`
pub fn consensus_init(
    p_het: f64,
    p_indel: f64,
    het_scale: f64,
    poly_mul: f64,
    qcal: &Qcal,
    mode: i32,
) -> ConsProbs {
    let mut v = Box::new([0.0f64; 960]);
    v[POLY_MUL] = poly_mul;
    for i in 0..25 {
        v[PRIOR + i] = p_het / 6.;
    }
    for i in [0, 6, 12, 18, 24] {
        v[PRIOR + i] = 1.;
    }
    let mut i = 4;
    while i < 24 {
        v[PRIOR + i] = p_indel / 6.;
        i += 5;
    }
    for i in 20..24 {
        v[PRIOR + i] = p_indel / 6.;
    }
    for (j, k) in [0, 1, 2, 3, 4, 6, 7, 8, 9, 12, 13, 14, 18, 19, 24]
        .iter()
        .enumerate()
    {
        v[LPRIOR15 + j] = v[PRIOR + k].ln();
    }
    for i in 1..101usize {
        let ii = i as i64;
        let mut prob = 1. - pow10(f64::from(-qcal.get(Qcal::S, ii)) / 10.0);
        v[P_MM + i] = prob.ln();
        v[P_XX + i] = ((1. - prob) / 3.).ln();
        v[P_XM + i] = ((v[P_MM + i].exp() + v[P_XX + i].exp()) / 2.).ln();
        v[P_XM + i] += het_scale.ln();
        if mode == MODE_BAYES_116 {
            v[P_MM2 + i] = v[P_MM + i];
            v[P_OM + i] = v[P_XM + i];
            v[P_UM + i] = v[P_XM + i];
            v[P_OX + i] = v[P_XX + i];
            v[P_OO + i] = v[P_XX + i];
            v[P_UU + i] = v[P_XX + i];
        } else {
            prob = 1. - pow10(f64::from(-qcal.get(Qcal::O, ii)) / 10.0);
            v[P_OO + i] = ((1. - prob) / 3.).ln();
            if v[P_OO + i] > v[P_MM + i] - 0.5 {
                v[P_OO + i] = v[P_MM + i] - 0.5;
            }
            v[P_OX + i] = ((v[P_OO + i].exp() + v[P_XX + i].exp()) / 2.).ln();
            v[P_OM + i] = ((v[P_OO + i].exp() + v[P_MM + i].exp()) / 2.).ln();
            if v[P_OM + i] > v[P_XM + i] + 0.5 {
                v[P_OM + i] = v[P_XM + i] + 0.5;
            }
            prob = 1. - pow10(f64::from(-qcal.get(Qcal::U, ii)) / 10.0);
            v[P_MM2 + i] = prob.ln();
            v[P_UU + i] = ((1. - prob) / 3.).ln();
            if v[P_UU + i] > v[P_MM + i] - 0.5 {
                v[P_UU + i] = v[P_MM + i] - 0.5;
            }
            v[P_UM + i] = ((v[P_UU + i].exp() + v[P_MM2 + i].exp()) / 2.).ln();
        }
    }
    for a in [P_MM, P_XX, P_XM, P_MM2, P_OO, P_OX, P_OM, P_UU, P_UM] {
        v[a] = v[a + 1];
    }
    let mut cp = ConsProbs {
        v,
        q1: Box::new([[0.0; 3]; 256]),
        q2: Box::new([[0.0; 6]; 256]),
    };
    for i in 0..256 {
        let q = i as i64;
        let xx = cp.at(P_XX, q);
        cp.q1[i] = [xx, cp.at(P_MM, q) - xx, cp.at(P_XM, q) - xx];
        cp.q2[i] = [P_OO, P_OM, P_OX, P_UU, P_UM, P_MM2].map(|a| cp.at(a, q));
    }
    cp
}

/// `fast_log2`
#[inline]
pub fn fast_log2(val: f64) -> f64 {
    let mut x = val.to_bits();
    let e = (((x >> 52) & 2047) as i32) - 1024;
    x &= !(2047u64 << 52);
    x = x.wrapping_add(1023u64 << 52);
    let d = f64::from_bits(x);
    let v = ((-1. / 3.) * d + 2.) * d - 2. / 3.;
    f64::from(e) + v
}

#[inline]
fn ph_log(x: f64) -> f64 {
    -TENLOG2OVERLOG10 * fast_log2(x)
}

/// `homopoly_qual_fix`
pub fn homopoly_qual_fix(b: &mut Bam, ph2err: &[f64; 256]) {
    let n = b.l_qseq();
    let mut i = 0usize;
    while i < n {
        let s = i;
        let base = b.seqi(i);
        while i + 1 < n && b.seqi(i + 1) == base {
            i += 1;
        }
        if s != i {
            let (mut j, mut k) = (s, i);
            let q = b.qual_mut();
            while j < k {
                let e = ph2err[q[j] as usize] + ph2err[q[k] as usize];
                let nq = d2u8(-fast_log2(e / 2.) * 3.0104 + 0.49);
                q[j] = nq;
                q[k] = nq;
                j += 1;
                k -= 1;
            }
        }
        i += 1;
    }
}

/// `ph2err` of `homopoly_qual_fix`: `pow(10, i/-10.0)`.
pub fn ph2err_table() -> [f64; 256] {
    let mut t = [0.0; 256];
    for (i, x) in t.iter_mut().enumerate() {
        *x = pow10(i as f64 / -10.0);
    }
    t
}

/// The options `nm_init` and the callers use.
pub struct Params {
    pub mode: i32,
    pub use_qual: bool,
    pub min_qual: i32,
    pub adj_qual: bool,
    pub use_mqual: bool,
    pub scale_mqual: f64,
    pub nm_adjust: bool,
    pub nm_halo: i32,
    pub sc_cost: i32,
    pub low_mqual: i32,
    pub high_mqual: i32,
    pub min_depth: i32,
    pub call_fract: f64,
    pub het_fract: f64,
    pub cons_cutoff: i32,
    pub ambig: bool,
    pub default_qual: i32,
    pub homopoly_fix: f64,
}

/// `nm_init`: 1 keep, 0 drop. The local NM array goes into `r.cd` (`r.has_cd`); `codes` is
/// scratch space reused from read to read.
pub fn nm_init(o: &Params, r: &mut Read, ph2err: &[f64; 256], codes: &mut Vec<u8>) -> i32 {
    if !o.use_mqual {
        return 1;
    }
    let Read { b, cd, has_cd } = r;
    let qlen = b.l_qseq() as i32;
    if qlen <= 0 {
        return 0;
    }
    let ql = qlen as usize;
    let local_nm = cd;
    local_nm.clear();
    local_nm.resize(ql, 0);
    let poly_adj = if o.homopoly_fix != 0.0 {
        o.homopoly_fix
    } else {
        1.
    };
    // The 4-bit bases, decoded once.
    {
        // 0 past a short sequence field.
        codes.clear();
        codes.resize(ql.div_ceil(2) * 2, 0);
        for (c, &x) in codes.as_chunks_mut::<2>().0.iter_mut().zip(b.seq()) {
            c[0] = x >> 4;
            c[1] = x & 0xf;
        }
        codes.truncate(ql);
    }
    let codes = &codes[..ql];

    if o.adj_qual {
        let qual = &b.qual()[..ql];
        let q = |i: i32| -> i32 { i32::from(qual[i as usize]) };
        // min(q[lo..=hi]) over a non-empty in-range window.
        let qwin = |lo: i32, hi: i32| -> i32 {
            i32::from(
                qual[lo as usize..=hi as usize]
                    .iter()
                    .copied()
                    .min()
                    .unwrap_or(u8::MAX),
            )
        };
        let seqi = |i: i32| -> u8 { codes[i as usize] };
        // t of the main loop: an integer whenever `poly_adj` is 1 (d2i of an exact sum).
        let unit = poly_adj == 1.0;
        let b116 = o.mode == MODE_BAYES_116;
        const QHALO: i32 = 8;
        const QHALOP: i32 = 2;
        let mut qmin = q(0);
        let mut qminp = q(0);
        let mut base = seqi(0);
        let mut polyl = 0i32;
        let mut polyr: i32;

        let mut i = 1;
        while i < qlen {
            if seqi(i) != base {
                break;
            }
            if i < QHALOP && qminp > q(i) {
                qminp = q(i);
            }
            i += 1;
        }

        i = 0;
        while i < qlen && i < QHALO {
            if qmin > q(i) {
                qmin = q(i);
            }
            i += 1;
        }

        if o.homopoly_fix == 0.0 && !b116 && i < qlen - QHALO {
            // The loop below without homopolymer fixing: `polyl` and `polyr` stay 0, so for
            // `i >= QHALO` the window is empty and `qminp` is the previous quality.
            debug_assert!(unit && i == QHALO);
            let (from, to) = (i as usize, (qlen - QHALO) as usize);
            for (v, &qb) in local_nm[from..to].iter_mut().zip(&qual[from..to]) {
                let qi = i32::from(qb);
                let t = qi / 3 + qminp;
                *v += if t < qi { qi - t } else { 0 };
                qminp = qi;
            }
            i = qlen - QHALO;
        }
        while i < qlen - QHALO {
            if o.homopoly_fix != 0.0 && seqi(i) != base {
                polyl = i;
                base = seqi(i);
                qminp = q(i);
                let mut j = i + 1;
                while j < qlen {
                    if seqi(j) != base {
                        break;
                    }
                    if i < QHALOP && qminp > q(j) {
                        qminp = q(j);
                    }
                    j += 1;
                }
                polyr = j - 1;
            } else {
                polyr = polyl;
            }
            let pl = polyr - polyl;
            let qi = q(i);
            let t = if b116 {
                (qi + 5 * qmin) / 4
            } else if unit {
                qi / 3 + (qminp - pl * 2)
            } else {
                d2i(f64::from(qi / 3) + f64::from(qminp - pl * 2) * poly_adj)
            };
            local_nm[i as usize] += if t < qi { qi - t } else { 0 };

            let (lo, hi) = (polyl.max(i - QHALOP), polyr.min(i + QHALOP));
            qminp = if lo <= hi { qi.min(qwin(lo, hi)) } else { qi };

            // Only the BAYES_116 formula reads qmin.
            if b116 {
                if qmin > q(i + QHALO) {
                    qmin = q(i + QHALO);
                } else if qmin <= q(i - QHALO) {
                    qmin = qwin(i - QHALO + 1, i + QHALO).min(99);
                }
            }
            i += 1;
        }
        while i < qlen {
            let qi = q(i);
            let t = if o.mode == MODE_BAYES_116 {
                (qi + 5 * qmin) / 4
            } else if unit {
                qi / 3 + qminp
            } else {
                d2i(f64::from(qi / 3) + f64::from(qminp) * poly_adj)
            };
            local_nm[i as usize] += if t < qi { qi - t } else { 0 };
            i += 1;
        }
    }

    if o.homopoly_fix != 0.0 {
        homopoly_qual_fix(b, ph2err);
    }
    let b = &*b;

    // Homopolymer run lengths (capped at 100) in the top byte.
    let mut i = 0usize;
    while i < ql {
        let base = codes[i];
        let mut j = i + 1;
        while j < ql && codes[j] == base {
            j += 1;
        }
        let poly = ((j - i - 1) as i32).min(100);
        for v in &mut local_nm[i..j] {
            *v = (poly.max(*v >> 24) << 24) | (*v & ((1 << 24) - 1));
        }
        i = j;
    }

    let halo = o.nm_halo;
    let md: Option<&[u8]> = b.aux_get(b"MD").and_then(|v| {
        // bam_aux2Z: Z or H strings only.
        if matches!(v.first(), Some(b'Z') | Some(b'H')) {
            let s = &v[1..];
            let end = s.iter().position(|&c| c == 0).unwrap_or(s.len());
            Some(&s[..end])
        } else {
            None
        }
    });
    *has_cd = true;
    let Some(md) = md else {
        return 1;
    };

    // Soft-clip cost
    let ncig = b.cigar.len() as i32;
    let cig = |i: i32| -> u32 { cigar_at(b, i) };
    let sc_cost = o.sc_cost;
    if (cig(0) & 0xf) == 4 || ((cig(0) & 0xf) == 5 && ncig > 1 && (cig(1) & 0xf) == 4) {
        let mut i = 0;
        add_up(local_nm, &mut i, halo, sc_cost);
        add_up(local_nm, &mut i, halo.wrapping_mul(2), sc_cost >> 1);
    }
    if (cig(ncig - 1) & 0xf) == 4
        || ((cig(ncig - 1) & 0xf) == 5 && ncig > 1 && (cig(ncig - 2) & 0xf) == 4)
    {
        let mut i = qlen - 1;
        add_down(local_nm, &mut i, qlen.wrapping_sub(halo), sc_cost);
        add_down(
            local_nm,
            &mut i,
            qlen.wrapping_sub(halo.wrapping_mul(2)),
            sc_cost >> 1,
        );
    }

    // MD tag
    let mut pos: i32 = 0;
    let mut m = 0usize;
    while m < md.len() {
        let c = md[m];
        if c.is_ascii_digit() {
            let st = m;
            let mut acc: i64 = 0;
            let mut over = false;
            while m < md.len() && md[m].is_ascii_digit() {
                match acc
                    .checked_mul(10)
                    .and_then(|x| x.checked_add(i64::from(md[m] - b'0')))
                {
                    Some(x) => acc = x,
                    None => over = true,
                }
                m += 1;
            }
            let _ = st;
            let l = if over { i64::MAX } else { acc };
            pos = (i64::from(pos).wrapping_add(l)) as i32;
            continue;
        }
        if c == b'^' {
            m += 1;
            while m < md.len() && !md[m].is_ascii_digit() {
                m += 1;
            }
            continue;
        }
        let h2 = pos.wrapping_sub(halo.wrapping_mul(2));
        let mut i = if h2 >= 0 { h2 } else { 0 };
        add_up(local_nm, &mut i, pos.wrapping_sub(halo), 5);
        add_up(local_nm, &mut i, pos.wrapping_add(halo), 10);
        add_up(local_nm, &mut i, pos.wrapping_add(halo.wrapping_mul(2)), 5);
        m += 1;
    }
    1
}

/// `while (i < lim && i < qlen) nm[i++] += v;` (`qlen` is `nm.len()`, `i >= 0`).
#[inline]
fn add_up(nm: &mut [i32], i: &mut i32, lim: i32, v: i32) {
    let end = lim.min(nm.len() as i32);
    if *i < end {
        for x in &mut nm[*i as usize..end as usize] {
            *x = x.wrapping_add(v);
        }
        *i = end;
    }
}

/// `while (i >= lim && i >= 0) nm[i--] += v;` (`i < nm.len()`).
#[inline]
fn add_down(nm: &mut [i32], i: &mut i32, lim: i32, v: i32) {
    let lo = lim.max(0);
    if *i >= lo {
        for x in &mut nm[lo as usize..=*i as usize] {
            *x = x.wrapping_add(v);
        }
        *i = lo - 1;
    }
}

/// `bam_get_cigar(b)[i]` for any `i` as htslib lays the record out in memory (the read name
/// padded with NULs to a multiple of 4, then the CIGAR, sequence, qualities and tags).
fn cigar_at(b: &Bam, i: i32) -> u32 {
    let n = b.cigar.len() as i32;
    if (0..n).contains(&i) {
        return b.cigar[i as usize];
    }
    // Bytes from the start of the CIGAR in htslib's layout.
    let qn_end = 32 + b.data.get(8).copied().unwrap_or(0) as usize;
    let qname = b.data.get(32..qn_end).unwrap_or(&[]);
    let pad = (4 - qname.len() % 4) % 4;
    let cig_bytes = 4 * b.cigar.len();
    let byte_at = |k: i64| -> u8 {
        if k < 0 {
            // inside the padded name
            let padded = qname.len() + pad;
            let at = padded as i64 + k;
            if at < 0 {
                0
            } else if (at as usize) < qname.len() {
                qname[at as usize]
            } else {
                0
            }
        } else if (k as usize) < cig_bytes {
            b.cigar[k as usize / 4].to_le_bytes()[k as usize % 4]
        } else {
            let rest_at = qn_end + cig_bytes + (k as usize - cig_bytes);
            b.data.get(rest_at).copied().unwrap_or(0)
        }
    };
    let k = i64::from(i) * 4;
    u32::from_le_bytes([byte_at(k), byte_at(k + 1), byte_at(k + 2), byte_at(k + 3)])
}

/// `consensus_t`
#[derive(Clone, Copy, Default)]
pub struct Cons {
    pub call: i32,
    pub het_call: i32,
    pub het_logodd: i32,
    pub phred: i32,
    pub depth: i32,
}

/// `q2p[i]`; past the 101 entries C reads on into `mqual_pow_1m` (after 3 doubles of padding:
/// gcc aligns both arrays to 32 bytes).
#[inline]
fn q2p(i: usize) -> f64 {
    if i < 101 {
        Q2P[i]
    } else if i < 104 {
        0.0
    } else {
        MQUAL_POW_1M.get(i - 104).copied().unwrap_or(0.0)
    }
}

#[inline]
fn mqual_pow(i: i32) -> f64 {
    MQUAL_POW_1M.get(i as usize).copied().unwrap_or(0.0)
}

const MAP_SING: [i32; 15] = [0, 5, 5, 5, 5, 1, 5, 5, 5, 2, 5, 5, 3, 5, 4];
const MAP_HET: [i32; 15] = [0, 1, 2, 3, 4, 6, 7, 8, 9, 12, 13, 14, 18, 19, 24];
// =ACM GRSV TWYH KDBN *
const L: [usize; 32] = [
    5, 0, 1, 5, 2, 5, 5, 5, 3, 5, 5, 5, 5, 5, 5, 5, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,
];

/// `calculate_consensus_gap5`
fn gap5(items: &[Item], flags: i32, depth_in: i32, o: &Params, cp: &ConsProbs, et: &ETab) -> Cons {
    let min_e_exp = f64::from(f64::MIN_EXP) * 2f64.ln() + 1.;
    let mut s = [0.0f64; 15];
    let mut counts = [0i32; 6];
    let td = depth_in;
    let mut depth = 0i32;
    let poly_mul = cp.at(POLY_MUL, 0);
    let default_qual = o.default_qual as u8;

    for p in items {
        if i32::from(p.qual) < o.min_qual {
            continue;
        }
        if p.flags & I_REF_SKIP != 0 {
            continue;
        }
        let base = L[usize::from(p.base4) & 31];
        let mut qual: u8 = p.qual;
        if qual == 255 || (qual == 0 && p.flags & I_Q0_FF != 0) {
            qual = default_qual;
        }

        // nm_local and poly_len read the same entry of the read's local NM array.
        let nm_at = (p.flags & I_NM != 0).then_some((p.nm, p.flags & I_NM_IN != 0));

        if flags & CONS_MQUAL != 0 {
            let mut mqual = f64::from(p.mapq);
            if o.nm_adjust {
                // nm_local: tenths inside the read, whole units clamped to its ends.
                let nm = match nm_at {
                    None => 0.0,
                    Some((v, inside)) => {
                        let v = f64::from(v & ((1 << 24) - 1));
                        if inside { v / 10.0 } else { v }
                    }
                };
                mqual /= nm + 1.;
                mqual *= 1. + 2. * (0.5 - f64::from(if td > 30 { 30 } else { td }) / 60.0);
            }
            mqual *= o.scale_mqual;
            if mqual < f64::from(o.low_mqual) {
                mqual = f64::from(o.low_mqual);
            }
            if mqual > f64::from(o.high_mqual) {
                mqual = f64::from(o.high_mqual);
            }
            let pp = et.q2p[qual as usize];
            let m = mqual_pow(d2i(mqual));
            qual = d2u8(ph_log(pp + 0.75 * m - pp * m));
        }

        if qual < 1 {
            qual = 1;
        }

        // poly_len: the top byte inside the read, 0 outside.
        let poly = f64::from(match nm_at {
            Some((v, true)) => v >> 24,
            _ => 0,
        });
        let q2t = f64::from(qual) - (poly - 2.) * poly_mul;
        let qual2 = i64::from(if 1. > q2t { 1 } else { d2i(q2t) });

        let [xx, mm_, xm] = cp.q1[qual as usize];
        let [oo, om, ox, uu, um, mm] = match cp.q2.get(qual2 as usize) {
            Some(r) => *r,
            None => [P_OO, P_OM, P_OX, P_UU, P_UM, P_MM2].map(|a| cp.at(a, qual2)),
        };
        let (oo, om, ox, uu, um, mm) = (oo - xx, om - xx, ox - xx, uu - xx, um - xx, mm - xx);

        counts[base] += 1;

        match base {
            0 => {
                s[0] += mm_;
                s[1] += xm;
                s[2] += xm;
                s[3] += xm;
                s[4] += om;
                s[8] += ox;
                s[11] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            1 => {
                s[1] += xm;
                s[5] += mm_;
                s[6] += xm;
                s[7] += xm;
                s[8] += om;
                s[4] += ox;
                s[11] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            2 => {
                s[2] += xm;
                s[6] += xm;
                s[9] += mm_;
                s[10] += xm;
                s[11] += om;
                s[4] += ox;
                s[8] += ox;
                s[13] += ox;
                s[14] += oo;
            }
            3 => {
                s[3] += xm;
                s[7] += xm;
                s[10] += xm;
                s[12] += mm_;
                s[13] += om;
                s[4] += ox;
                s[8] += ox;
                s[11] += ox;
                s[14] += oo;
            }
            4 => {
                s[0] += uu;
                s[1] += uu;
                s[2] += uu;
                s[3] += uu;
                s[4] += um;
                s[5] += uu;
                s[6] += uu;
                s[7] += uu;
                s[8] += um;
                s[9] += uu;
                s[10] += uu;
                s[11] += um;
                s[12] += uu;
                s[13] += um;
                s[14] += mm;
            }
            _ => {
                s[0] += mm_;
                s[1] += mm_;
                s[2] += mm_;
                s[3] += mm_;
                s[4] += om;
                s[5] += mm_;
                s[6] += mm_;
                s[7] += mm_;
                s[8] += om;
                s[9] += mm_;
                s[10] += mm_;
                s[11] += om;
                s[12] += mm_;
                s[13] += om;
                s[14] += oo;
            }
        }
        depth += 1;
    }

    let mut shift = -f64::MAX;
    let mut max = -f64::MAX;
    let mut max_het = -f64::MAX;
    let mut call = 0usize;
    let mut het_call = 0usize;
    for (j, sj) in s.iter_mut().enumerate() {
        *sj += cp.at(LPRIOR15, j as i64);
        if shift < *sj {
            shift = *sj;
        }
        if j != 0 && j != 5 && j != 9 && j != 12 && j != 14 {
            if max_het < *sj {
                max_het = *sj;
                het_call = j;
            }
            continue;
        }
        if max < *sj {
            max = *sj;
            call = j;
        }
    }

    let mut norm = [0.0f64; 15];
    for x in s.iter_mut() {
        *x -= shift;
        let e = et.fast_exp(*x);
        *x = if *x > min_e_exp { e } else { f64::MIN_POSITIVE };
    }
    let (mut tot1, mut tot2) = (0.0f64, 0.0f64);
    for j in 0..15 {
        norm[j] += tot1;
        norm[14 - j] += tot2;
        tot1 += s[j];
        tot2 += s[14 - j];
    }

    if depth == 0 || depth == counts[5] {
        return Cons {
            call: 4,
            het_call: 0,
            het_logodd: 0,
            phred: 0,
            depth: 0,
        };
    }

    if norm[call] == 0.0 {
        norm[call] = f64::MIN_POSITIVE;
    }
    let ph = if s[call] == 1.0 && norm[call] < 0.01 {
        d2i(ph_log(norm[call]) + 0.5)
    } else {
        d2i(ph_log(1. - s[call] / (norm[call] + s[call])) + 0.5)
    };
    let mut c = Cons {
        depth,
        call: MAP_SING[call],
        phred: if ph < 0 { 0 } else { ph },
        ..Cons::default()
    };
    if norm[het_call] == 0.0 {
        norm[het_call] = f64::MIN_POSITIVE;
    }
    let ph = d2i(TENLOG2OVERLOG10 * (fast_log2(s[het_call]) - fast_log2(norm[het_call])) + 0.5);
    c.het_call = MAP_HET[het_call];
    c.het_logodd = ph;
    c
}

/// The model state shared by every column: probability tables and options.
pub struct Model {
    pub p: Params,
    pub recall: Option<ConsProbs>,
    pub precise: Option<ConsProbs>,
    pub et: ETab,
    pub ph2err: [f64; 256],
}

/// MIN/MAX of C (`((a)<(b)?(a):(b))`) on doubles.
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}

impl Model {
    /// `calculate_consensus_gap5m`
    fn gap5m(&self, items: &[Item], flags: i32, depth: i32) -> Cons {
        let o = &self.p;
        let cp_r = self.recall.as_ref().expect("recall table");
        if o.mode != MODE_MIXED {
            let cp = if o.mode == MODE_PRECISE {
                self.precise.as_ref().expect("precise table")
            } else {
                cp_r
            };
            return gap5(items, flags, depth, o, cp, &self.et);
        }
        let cp_p = self.precise.as_ref().expect("precise table");
        let cons_p = gap5(items, flags, depth, o, cp_p, &self.et);
        let mut cons_r = gap5(items, flags, depth, o, cp_r, &self.et);
        let mut cons = cons_p;
        if cons_p.phred > 0 && cons_r.phred > 0 && cons_p.call == cons_r.call {
            cons.phred += 20.min(cons_r.phred);
        } else if cons_p.het_logodd >= 0
            && cons_r.het_logodd >= 0
            && cons_p.het_call == cons_r.het_call
        {
            cons.het_logodd += 20.min(cons_r.het_logodd);
        } else if cons_p.het_logodd >= 0 {
            let q2 = cons_r.phred.max(cons_r.het_logodd);
            cons.het_logodd = 1.max(cons.het_logodd - q2 / 2);
        } else if cons_r.het_logodd >= 70 {
            let q1 = cons_p.phred;
            let q2 = cons_r.het_logodd;
            cons = cons_r;
            cons.het_logodd = d2i(cmin(
                15.,
                cmax(
                    f64::from((q2 - q1 * 2) / 2),
                    1. + f64::from(q2) / (f64::from(q1) + 1.0),
                ),
            ));
        } else if cons_r.het_logodd >= 0 {
            let q1 = cons_p.phred;
            let q2 = cons_r.het_logodd;
            cons = cons_r;
            cons.het_logodd = d2i(cmax(1., f64::from(q2) - 0.3 * f64::from(q1))
                + f64::from(5 * i32::from(cons_p.het_call == cons_r.het_call)));
            cons.phred = 0;
        } else if cons_r.het_logodd < 0 {
            cons_r.phred /= 2;
            if cons_r.phred > cons_p.phred {
                cons = cons_r;
            }
            cons.phred = 10.max(cons.phred);
        }
        cons
    }

    /// `consensus_base`: the base and quality of one column.
    pub fn consensus_base(&self, items: &[Item], depth: i32) -> (i32, i32) {
        let o = &self.p;
        if o.mode != MODE_SIMPLE {
            let flags = if o.use_mqual { CONS_MQUAL } else { 0 };
            let cons = self.gap5m(items, flags, depth);
            let (mut cb, mut cq);
            if cons.depth < o.min_depth && cons.call != 4 {
                cb = i32::from(b'N');
                cq = 0;
            } else if cons.het_logodd > 0 && o.ambig {
                const HET: &[u8; 25] = b"AMRWaMCSYcRSGKgWYKTtacgt*";
                cb = i32::from(HET[cons.het_call as usize]);
                cq = cons.het_logodd;
            } else {
                cb = i32::from(b"ACGT*"[cons.call as usize]);
                cq = cons.phred;
            }
            if cq < o.cons_cutoff
                && cb != i32::from(b'*')
                && cons.het_call % 5 != 4
                && cons.het_call / 5 != 4
            {
                cb = i32::from(b'N');
                cq = 0;
            }
            (cb, cq)
        } else {
            simple(items, o)
        }
    }
}

const SEQI2A: [i32; 16] = [0, 8, 0, 4, 0, 4, 0, 2, 0, 4, 0, 2, 0, 2, 0, 1];
const SEQI2C: [i32; 16] = [0, 0, 8, 4, 0, 0, 4, 2, 0, 0, 4, 2, 0, 0, 2, 1];
const SEQI2G: [i32; 16] = [0, 0, 0, 0, 8, 4, 4, 1, 0, 0, 0, 0, 4, 2, 2, 1];
const SEQI2T: [i32; 16] = [0, 0, 0, 0, 0, 0, 0, 0, 8, 4, 4, 2, 8, 2, 2, 1];

/// `calculate_consensus_simple`: `(base, qual)`.
fn simple(items: &[Item], o: &Params) -> (i32, i32) {
    let mut tot_depth = 0i32;
    let mut freq = [0i32; 17];
    let mut score = [0u64; 17];
    for p in items {
        let q = i32::from(p.qual);
        if q < o.min_qual {
            continue;
        }
        let b = i32::from(p.base4);
        let w = if o.use_qual { q } else { 1 };
        if (0..16).contains(&b) {
            let b = b as usize;
            for (slot, tab) in [(1usize, &SEQI2A), (2, &SEQI2C), (4, &SEQI2G), (8, &SEQI2T)] {
                let qq = tab[b].wrapping_mul(w);
                freq[slot] += i32::from(qq != 0);
                score[slot] = score[slot].wrapping_add(if qq != 0 { qq as i64 as u64 } else { 0 });
            }
        } else {
            freq[16] += 1;
            score[16] = score[16].wrapping_add(8i32.wrapping_mul(w) as i64 as u64);
        }
        tot_depth += 1;
    }
    let _ = freq;

    let mut tscore: u64 = 0;
    for i in 0..5 {
        tscore = tscore.wrapping_add(score[1 << i]);
    }
    let (mut call1, mut call2) = (15usize, 15usize);
    let (mut score1, mut score2) = (0u64, 0u64);
    for i in 0..5 {
        let c = 1usize << i;
        if score1 < score[c] {
            score2 = score1;
            call2 = call1;
            score1 = score[c];
            call1 = c;
        } else if score2 < score[c] {
            score2 = score[c];
            call2 = c;
        }
    }
    let mut used_score = score1;
    let mut used_base = call1;
    if score2 as f64 >= o.het_fract * score1 as f64 && o.ambig {
        used_base |= call2;
        used_score = used_score.wrapping_add(score2);
    }
    if tot_depth < o.min_depth || (used_score as f64) < o.call_fract * tscore as f64 {
        used_base = if call1 == 16 { 16 } else { 0 };
    }
    const HET: &[u8; 32] = b"NACMGRSVTWYHKDBN*ac?g???t???????";
    let qual = if used_base != 0 {
        d2i(100.0 * used_score as f64 / tscore as f64)
    } else {
        0
    };
    (i32::from(HET[used_base]), qual)
}
