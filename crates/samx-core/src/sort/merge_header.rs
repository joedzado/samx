//! Header merging for `samtools merge`: `merged_header_t`, `trans_tbl_init`, `trans_rg_pg`,
//! `finish_rg_pg` and `finish_merged_header` in samtools 1.25 `bam_sort.c`.
//!
//! The merged header is `@HD` (the first one seen), every distinct `@SQ` in order of first
//! appearance, then the `@RG`, `@PG` and `@CO` lines of all inputs in file order. `@RG` and `@PG`
//! IDs that collide get a random `-XXXXXXXX` suffix (from htslib's own `lrand48`, seeded with
//! `-s`) unless `-c` / `-p` merge them.

use std::collections::{HashMap, HashSet};

use crate::header::{Header, line_tag};

/// `hts_srand48` / `hts_lrand48` (the POSIX `drand48` family).
pub struct Rand48(u64);

impl Rand48 {
    pub fn new(seed: i64) -> Self {
        Self(((seed as u64 & 0xffff_ffff) << 16) | 0x330e)
    }

    /// `lrand48`: 31 random bits.
    pub fn lrand48(&mut self) -> u32 {
        self.0 = self.0.wrapping_mul(0x5_deec_e66d).wrapping_add(0xb) & 0xffff_ffff_ffff;
        (self.0 >> 17) as u32
    }
}

/// What one input's records need: `trans_tbl_t`.
#[derive(Default)]
pub struct TransTbl {
    pub tid_trans: Vec<i32>,
    /// Input ID -> output ID; `None` marks an ID already reported missing (the tag is dropped).
    pub rg: HashMap<Vec<u8>, Option<Vec<u8>>>,
    pub pg: HashMap<Vec<u8>, Option<Vec<u8>>>,
    pub lost_coord_sort: bool,
}

/// A header line and its `ID`.
type IdLine = (Vec<u8>, Vec<u8>);

pub struct MergedHeader {
    hd: Option<Vec<u8>>,
    sq_lines: Vec<Vec<u8>>,
    sq_tids: HashMap<Vec<u8>, i32>,
    out_rg: Vec<u8>,
    out_pg: Vec<u8>,
    out_co: Vec<u8>,
    rg_ids: HashSet<Vec<u8>>,
    pg_ids: HashSet<Vec<u8>>,
    rng: Rand48,
}

fn is_hd(line: &[u8]) -> bool {
    line.starts_with(b"@HD") && (line.len() == 3 || line[3] == b'\t')
}

fn text_lines(h: &Header) -> impl Iterator<Item = &[u8]> {
    h.text().split(|&b| b == b'\n').filter(|l| !l.is_empty())
}

/// `gen_unique_id`
fn gen_unique_id(
    prefix: &[u8],
    existing: &HashSet<Vec<u8>>,
    always_suffix: bool,
    rng: &mut Rand48,
) -> Vec<u8> {
    if !always_suffix && !existing.contains(prefix) {
        return prefix.to_vec();
    }
    loop {
        let mut id = prefix.to_vec();
        id.extend_from_slice(format!("-{:08X}", rng.lrand48()).as_bytes());
        if !existing.contains(&id) {
            return id;
        }
    }
}

/// Replace the value of the first `\tID:` tag of `line` (htslib stops the value at the first
/// byte below `\n` as a signed char: a tab, or any byte >= 0x80).
fn replace_id(line: &[u8], new_id: &[u8]) -> Option<Vec<u8>> {
    let at = line.windows(4).position(|w| w == b"\tID:")? + 4;
    let mut end = at;
    while end < line.len() && (line[end] as i8) >= b'\n' as i8 {
        end += 1;
    }
    let mut out = line[..at].to_vec();
    out.extend_from_slice(new_id);
    out.extend_from_slice(&line[end..]);
    Some(out)
}

impl MergedHeader {
    pub fn new(seed: i64) -> Self {
        Self {
            hd: None,
            sq_lines: Vec::new(),
            sq_tids: HashMap::new(),
            out_rg: Vec::new(),
            out_pg: Vec::new(),
            out_co: Vec::new(),
            rg_ids: HashSet::new(),
            pg_ids: HashSet::new(),
            rng: Rand48::new(seed),
        }
    }

    pub fn have_hd(&self) -> bool {
        self.hd.is_some()
    }

    /// `trans_tbl_init`: fold `h` into the merged header and build the translation table for
    /// its records. `Err` is the message samtools prints.
    pub fn add_header(
        &mut self,
        h: &Header,
        merge_rg: bool,
        merge_pg: bool,
        copy_co: bool,
        rg_override: Option<&[u8]>,
    ) -> Result<TransTbl, String> {
        let mut tbl = TransTbl::default();
        // @HD (only the first one is kept).
        if self.hd.is_none()
            && let Some(l) = text_lines(h).find(|l| is_hd(l))
        {
            self.hd = Some(l.to_vec());
        }
        // @SQ
        let mut first_sq: HashMap<&[u8], &[u8]> = HashMap::new();
        for l in text_lines(h).filter(|l| l.starts_with(b"@SQ\t")) {
            if let Some(sn) = line_tag(l, b"SN") {
                first_sq.entry(sn).or_insert(l);
            }
        }
        let mut min_tid = -1i32;
        for name in h.parsed().reference_sequences().keys() {
            let name: &[u8] = name.as_ref();
            let tid = match self.sq_tids.get(name) {
                Some(&t) => t,
                None => {
                    let Some(line) = first_sq.get(name) else {
                        return Err(format!(
                            "failed to get @SQ SN:{} from header",
                            String::from_utf8_lossy(name)
                        ));
                    };
                    let t = self.sq_lines.len() as i32;
                    self.sq_lines.push(line.to_vec());
                    self.sq_tids.insert(name.to_vec(), t);
                    t
                }
            };
            tbl.tid_trans.push(tid);
            if tid > min_tid {
                min_tid = tid;
            } else {
                tbl.lost_coord_sort = true;
            }
        }
        // @RG, @PG
        let collect = |kind: &[u8]| -> Result<Vec<IdLine>, String> {
            text_lines(h)
                .filter(|l| l.starts_with(kind) && l.get(3) == Some(&b'\t'))
                .map(|l| {
                    line_tag(l, b"ID")
                        .map(|id| (id.to_vec(), l.to_vec()))
                        .ok_or_else(|| "failed to get ID from header line".to_string())
                })
                .collect()
        };
        let rg_in = collect(b"@RG")?;
        let pg_in = collect(b"@PG")?;
        let mut rg_lines = Self::trans_rg_pg(
            true,
            &rg_in,
            merge_rg,
            &mut self.rg_ids,
            &mut tbl.rg,
            rg_override,
            &mut self.rng,
        )?;
        let mut pg_lines = Self::trans_rg_pg(
            false,
            &pg_in,
            merge_pg,
            &mut self.pg_ids,
            &mut tbl.pg,
            None,
            &mut self.rng,
        )?;
        Self::finish_rg_pg(true, &mut rg_lines, &tbl.pg, &mut self.out_rg);
        Self::finish_rg_pg(false, &mut pg_lines, &tbl.pg, &mut self.out_pg);
        if copy_co {
            for l in text_lines(h).filter(|l| l.starts_with(b"@CO")) {
                self.out_co.extend_from_slice(l);
                self.out_co.push(b'\n');
            }
        }
        Ok(tbl)
    }

    /// `trans_rg_pg`: the lines to add to the output, with `known` and `map` updated.
    fn trans_rg_pg(
        is_rg: bool,
        input: &[IdLine],
        merge: bool,
        known: &mut HashSet<Vec<u8>>,
        map: &mut HashMap<Vec<u8>, Option<Vec<u8>>>,
        over: Option<&[u8]>,
        rng: &mut Rand48,
    ) -> Result<Vec<Vec<u8>>, String> {
        let mut out: Vec<Vec<u8>> = Vec::new();
        for (orig_id, line) in input {
            let mut not_found = !known.contains(orig_id);
            let (transformed, changed) = if let Some(o) = over {
                let t = o.to_vec();
                not_found = !known.contains(&t);
                (t, true)
            } else if not_found || merge {
                (orig_id.clone(), false)
            } else {
                not_found = true;
                (gen_unique_id(orig_id, known, true, rng), true)
            };
            if not_found {
                let new_line = if changed {
                    replace_id(line, &transformed).ok_or_else(|| {
                        format!(
                            "failed to find ID in \"{}\"\n",
                            String::from_utf8_lossy(line)
                        )
                    })?
                } else {
                    line.clone()
                };
                out.push(new_line);
                known.insert(transformed.clone());
            }
            map.insert(orig_id.clone(), Some(transformed));
        }
        // No @RG lines were added while overriding: add one.
        if is_rg
            && let Some(o) = over
            && out.is_empty()
        {
            let id = gen_unique_id(o, known, false, rng);
            let mut line = b"@RG\tID:".to_vec();
            line.extend_from_slice(&id);
            out.push(line);
            known.insert(id.clone());
            map.insert(Vec::new(), Some(id));
        }
        Ok(out)
    }

    /// `finish_rg_pg`: fix the `PG:` (`@RG`) or `PP:` (`@PG`) cross references and append the
    /// lines to `out`.
    fn finish_rg_pg(
        is_rg: bool,
        lines: &mut Vec<Vec<u8>>,
        pg_map: &HashMap<Vec<u8>, Option<Vec<u8>>>,
        out: &mut Vec<u8>,
    ) {
        let search: &[u8] = if is_rg { b"\tPG:" } else { b"\tPP:" };
        for line in lines.drain(..) {
            let (mut pos1, mut pos2) = (0, 0);
            let mut new_id: Option<&Vec<u8>> = None;
            if let Some(at) = line.windows(4).position(|w| w == search) {
                let start = at + 4;
                let end = line[start..]
                    .iter()
                    .position(|&b| b == b'\t')
                    .map_or(line.len(), |p| start + p);
                // C strings end at a NUL.
                let end = line[start..end]
                    .iter()
                    .position(|&b| b == 0)
                    .map_or(end, |p| start + p);
                let id = &line[start..end];
                match pg_map.get(id) {
                    None => eprintln!(
                        "[W::finish_rg_pg] Tag {}{} not found in @PG records",
                        String::from_utf8_lossy(&search[1..]),
                        String::from_utf8_lossy(id)
                    ),
                    Some(v) => {
                        new_id = v.as_ref();
                        pos1 = start;
                        pos2 = end;
                    }
                }
            }
            if pos1 > 0 {
                out.extend_from_slice(&line[..pos1]);
            }
            if let Some(n) = new_id {
                out.extend_from_slice(n);
            }
            out.extend_from_slice(&line[pos2..]);
            out.push(b'\n');
        }
    }

    /// `finish_merged_header`: the output header. `reset_order` (a target order that broke
    /// coordinate sorting) makes the `@HD` line unsorted.
    pub fn finish(self, reset_order: bool) -> Result<Header, String> {
        let mut text = Vec::new();
        if let Some(hd) = &self.hd {
            text.extend_from_slice(hd);
            text.push(b'\n');
        }
        for l in &self.sq_lines {
            text.extend_from_slice(l);
            text.push(b'\n');
        }
        text.extend_from_slice(&self.out_rg);
        text.extend_from_slice(&self.out_pg);
        text.extend_from_slice(&self.out_co);
        let mut header = Header::from_text(text).map_err(|e| e.to_string())?;
        if reset_order && self.hd.is_some() {
            super::header::update_hd(
                &mut header,
                &[(*b"SO", b"unsorted".to_vec())],
                &[*b"SS", *b"GO"],
            )
            .map_err(|e| e.to_string())?;
        }
        Ok(header)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rand48_matches_posix() {
        // srand48(1): lrand48() yields 89400484, 976015093, 1792756325 (glibc).
        let mut r = Rand48::new(1);
        assert_eq!(r.lrand48(), 89400484);
        assert_eq!(r.lrand48(), 976015093);
        assert_eq!(r.lrand48(), 1792756325);
    }

    #[test]
    fn id_replacement() {
        assert_eq!(
            replace_id(b"@RG\tID:a\tSM:x", b"a-1").unwrap(),
            b"@RG\tID:a-1\tSM:x"
        );
        assert_eq!(replace_id(b"@RG\tID:a", b"b").unwrap(), b"@RG\tID:b");
        assert!(replace_id(b"@RG\tSM:x", b"b").is_none());
    }

    fn header(t: &str) -> Header {
        Header::from_text(t.as_bytes().to_vec()).unwrap()
    }

    #[test]
    fn collisions_and_pg_links() {
        let mut m = MergedHeader::new(1);
        let a = header(
            "@HD\tVN:1.6\n@SQ\tSN:x\tLN:5\n@RG\tID:g\n@PG\tID:p\tPN:a\n@PG\tID:q\tPN:b\tPP:p\n",
        );
        let b = header(
            "@SQ\tSN:y\tLN:6\n@SQ\tSN:x\tLN:5\n@RG\tID:g\n@PG\tID:p\tPN:c\n@PG\tID:r\tPN:d\tPP:p\n",
        );
        let ta = m.add_header(&a, false, false, true, None).unwrap();
        let tb = m.add_header(&b, false, false, true, None).unwrap();
        assert_eq!(ta.tid_trans, vec![0]);
        assert_eq!(tb.tid_trans, vec![1, 0]);
        assert!(tb.lost_coord_sort);
        let h = m.finish(false).unwrap();
        let t = String::from_utf8(h.text().to_vec()).unwrap();
        assert!(
            t.starts_with("@HD\tVN:1.6\n@SQ\tSN:x\tLN:5\n@SQ\tSN:y\tLN:6\n@RG\tID:g\n@RG\tID:g-")
        );
        // The colliding @PG p was renamed and r's PP follows it.
        let new_p = tb.pg[&b"p".to_vec()].clone().unwrap();
        assert!(new_p.starts_with(b"p-"));
        assert!(t.contains(&format!("PN:d\tPP:{}", String::from_utf8_lossy(&new_p))));
    }
}
