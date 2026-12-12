//! `samtools merge` (`bam_merge_core2` in samtools 1.25 `bam_sort.c`).
//!
//! Each input is read on its own thread (a BAM through the raw record reader `sort` uses, SAM and
//! CRAM through the format readers, regions through the index) and handed to the merge as batches
//! of records in written BAM form. The merge itself is the klib-heap k-way merge of `sort`
//! ([`Merger`]), so ties, `POS -2` records and the comparison quirks behave as in samtools.
//! Records are translated on the way in exactly as `bam_translate` does: reference ids go through
//! the merged `@SQ` list and `RG` / `PG` tags through the renamed IDs.

use std::io::{self, BufWriter};
use std::path::PathBuf;
use std::sync::mpsc::{self, Receiver, SyncSender};

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::RecordBuf;

use super::engine::{Arena, DynSource, Merger, Source};
use super::input::{Input, OpenError, normalize_sam_record};
use super::merge_header::{MergedHeader, TransTbl};
use super::order::{ByTag, Coordinate, Order, QueryName, TemplateCoordinate};
use super::output::{IndexPushError, OutKind, RecordWriter};
use super::record::{RawRecord, ReadError, aux_get, aux2z, from_bam_block, skip_aux};
use super::{Diag, SortError, SortOrder, errno_text, output_names};
use crate::header::Header;
use crate::index::IdxFormat;
use crate::io::ReaderOptions;
use crate::region::{self, IndexedReader, Region};

/// Everything `bam_merge_core2` gets from the command line.
#[derive(Clone, Debug)]
pub struct MergeConfig {
    pub inputs: Vec<String>,
    /// `-X`: one index file per input.
    pub index_files: Option<Vec<String>>,
    /// `-h`
    pub header_file: Option<String>,
    pub reference: Option<PathBuf>,
    /// htslib `CRAM_OPT_DECODE_MD` (`--input-fmt-option decode_md`): MD/NM generated for CRAM.
    pub decode_md: bool,
    /// `--input-fmt-option filter=EXPR` (the last one): applied to every input's records.
    pub filter_expr: Option<String>,
    pub order: SortOrder,
    /// Output name as given (`-` is stdout; may carry `##idx##<index>`).
    pub output: String,
    pub out_kind: OutKind,
    /// htslib compression level (-1 = default).
    pub level: i32,
    /// CRAM output's settings (`--output-fmt-option`s, the reference).
    pub cram: Option<crate::cram_write::CramOptions>,
    pub write_index: bool,
    /// Output compression threads (at least 1).
    pub threads: usize,
    /// `-r`
    pub attach_rg: bool,
    /// `-c`
    pub combine_rg: bool,
    /// `-p`
    pub combine_pg: bool,
    /// `-R`
    pub region: Option<String>,
    /// `-L`, as merged regions (`bed_unify` + `bed_reglist`).
    pub bed_regions: Option<Vec<Region>>,
    /// `-s`
    pub seed: i64,
    /// `@PG` command line, `None` with `--no-PG`.
    pub pg: Option<String>,
}

#[derive(Clone)]
enum Query {
    Single(Region),
    Multi(Vec<Region>),
}

enum Msg {
    /// The index (if any) is loaded; records follow.
    Ready,
    IndexFail,
    Data(Vec<u8>),
    End,
    Err(ReadError),
}

const BATCH_BYTES: usize = 1 << 17;

/// With an input filter the readers take turns at their first record (samtools reads the first
/// record of each input in order and stops at the first that fails, so a failing filter
/// expression is reported once, for the first input, not once per reader thread).
struct Gate {
    turn: std::sync::Mutex<usize>,
    cv: std::sync::Condvar,
}

const GATE_ABORT: usize = usize::MAX;

/// One reader's place in the [`Gate`]: dropped (or `abort`ed) without `pass` closes the gate.
struct Turn {
    gate: std::sync::Arc<Gate>,
    i: usize,
    done: bool,
}

impl Turn {
    /// Wait for this input's turn; false when an earlier input already failed.
    fn wait(&self) -> bool {
        let mut t = self.gate.turn.lock().unwrap_or_else(|e| e.into_inner());
        while *t != self.i && *t != GATE_ABORT {
            t = self.gate.cv.wait(t).unwrap_or_else(|e| e.into_inner());
        }
        *t == self.i
    }

    /// The first record (or the end of the input) was read: the next input may go.
    fn pass(&mut self) {
        if !self.done {
            self.done = true;
            let mut t = self.gate.turn.lock().unwrap_or_else(|e| e.into_inner());
            if *t == self.i {
                *t = self.i + 1;
            }
            self.gate.cv.notify_all();
        }
    }
}

impl Drop for Turn {
    fn drop(&mut self) {
        if !self.done {
            let mut t = self.gate.turn.lock().unwrap_or_else(|e| e.into_inner());
            *t = GATE_ABORT;
            self.gate.cv.notify_all();
        }
    }
}

struct Batcher {
    buf: Vec<u8>,
    tx: SyncSender<Msg>,
}

impl Batcher {
    /// Add a record; false when the merge is gone.
    fn push(&mut self, rec: &[u8]) -> bool {
        self.buf
            .extend_from_slice(&(rec.len() as u32).to_le_bytes());
        self.buf.extend_from_slice(rec);
        self.buf.len() < BATCH_BYTES || self.flush()
    }

    fn flush(&mut self) -> bool {
        self.buf.is_empty()
            || self
                .tx
                .send(Msg::Data(std::mem::take(&mut self.buf)))
                .is_ok()
    }
}

/// A `RecordBuf` in written BAM form (as `sort`'s SAM and CRAM input does).
fn encode(
    w: &mut bam::io::Writer<Vec<u8>>,
    parsed: &sam::Header,
    n_targets: i32,
    rb: &RecordBuf,
    rec: &mut Vec<u8>,
) -> Result<(), ReadError> {
    use noodles::sam::alignment::io::Write as _;
    w.get_mut().clear();
    w.write_alignment_record(parsed, rb)
        .map_err(|e| ReadError::io(&e))?;
    rec.clear();
    rec.extend_from_slice(&w.get_ref()[4..]);
    from_bam_block(rec, n_targets)
}

/// The reader thread of one input.
#[allow(clippy::too_many_arguments)]
fn reader_thread(
    path: String,
    index: Option<String>,
    reference: Option<PathBuf>,
    decode_md: bool,
    filter_expr: Option<String>,
    mut turn: Option<Turn>,
    threads: usize,
    hdr_tx: SyncSender<Result<Header, OpenError>>,
    start_rx: Receiver<Option<Query>>,
    tx: SyncSender<Msg>,
) {
    let (mut input, header) = match Input::open(&path, reference.clone(), threads) {
        Ok(x) => x,
        Err(e) => {
            let _ = hdr_tx.send(Err(e));
            return;
        }
    };
    input.set_decode_md(decode_md);
    let filter = filter_expr
        .as_deref()
        .map(|e| crate::filter::RecordFilter::new(e, &header));
    input.set_filter(filter.clone());
    if input.is_unrecognised() {
        let _ = hdr_tx.send(Err(OpenError::Header));
        return;
    }
    if hdr_tx.send(Ok(header.clone())).is_err() {
        return;
    }
    let Ok(query) = start_rx.recv() else {
        return;
    };
    let mut batcher = Batcher {
        buf: Vec::new(),
        tx: tx.clone(),
    };
    match query {
        None => {
            if tx.send(Msg::Ready).is_err() {
                return;
            }
            if turn.as_ref().is_some_and(|t| !t.wait()) {
                return;
            }
            let res = input.for_each(&header, |rec| {
                if let Some(t) = turn.as_mut() {
                    t.pass();
                }
                if batcher.push(rec) { Ok(()) } else { Err(()) }
            });
            match res {
                Ok(()) => {
                    if let Some(t) = turn.as_mut() {
                        t.pass();
                    }
                    if batcher.flush() {
                        let _ = tx.send(Msg::End);
                    }
                }
                Err(Ok(())) => {}
                Err(Err(e)) => {
                    if batcher.flush() {
                        let _ = tx.send(Msg::Err(e));
                    }
                }
            }
        }
        Some(q) => {
            let sam_text = input.is_sam_text();
            drop(input);
            let opts = ReaderOptions {
                reference,
                fai_list: None,
                threads: 0,
                minimal: false,
                shared_reference: false,
            };
            let opened =
                IndexedReader::open_with_header(&path, index.as_deref(), &opts, Some(&header));
            let mut ir = match opened {
                Ok(mut ir) => {
                    ir.set_decode_md(decode_md);
                    ir.set_filter(filter);
                    ir
                }
                Err(_) => {
                    let _ = tx.send(Msg::IndexFail);
                    return;
                }
            };
            if tx.send(Msg::Ready).is_err() {
                return;
            }
            if turn.as_ref().is_some_and(|t| !t.wait()) {
                return;
            }
            let parsed = header.parsed().clone();
            let n_targets = parsed.reference_sequences().len() as i32;
            let mut w = bam::io::Writer::from(Vec::new());
            let mut rec = Vec::new();
            let mut failed: Option<ReadError> = None;
            let mut cb = |rb: &RecordBuf| -> io::Result<bool> {
                let normalized;
                let rb = if sam_text {
                    match normalize_sam_record(rb) {
                        Some(n) => {
                            normalized = n;
                            &normalized
                        }
                        None => rb,
                    }
                } else {
                    rb
                };
                if let Err(e) = encode(&mut w, &parsed, n_targets, rb, &mut rec) {
                    failed = Some(e);
                    return Ok(false);
                }
                if let Some(t) = turn.as_mut() {
                    t.pass();
                }
                Ok(batcher.push(&rec))
            };
            let res = match &q {
                Query::Single(r) => ir.query(&header, r, &mut cb),
                Query::Multi(l) => ir.query_multi(&header, l, &mut cb),
            };
            if let Err(e) = res {
                failed = Some(ReadError::io(&e));
            }
            match failed {
                None => {
                    if let Some(t) = turn.as_mut() {
                        t.pass();
                    }
                    if batcher.flush() {
                        let _ = tx.send(Msg::End);
                    }
                }
                Some(e) => {
                    if batcher.flush() {
                        let _ = tx.send(Msg::Err(e));
                    }
                }
            }
        }
    }
}

/// The merge's view of one input: records translated into the merged header.
struct Feed {
    name: String,
    rx: Receiver<Msg>,
    buf: Vec<u8>,
    at: usize,
    done: bool,
    first: bool,
    tbl: TransTbl,
    /// The first record, read (and translated) before the output is opened.
    stash: Option<Vec<u8>>,
}

fn append_z(rec: &mut Vec<u8>, tag: [u8; 2], value: &[u8]) {
    rec.extend_from_slice(&tag);
    rec.push(b'Z');
    rec.extend_from_slice(value);
    rec.push(0);
}

/// `bam_aux_del` for the first `tag`: true when one was found (and removed).
fn aux_del(rec: &mut Vec<u8>, tag: [u8; 2]) -> bool {
    let aux = rec.aux();
    let base = rec.len() - aux.len();
    let Ok(Some(i)) = aux_get(aux, tag) else {
        return false;
    };
    let Some(end) = skip_aux(aux, i) else {
        return false;
    };
    rec.drain(base + i - 2..base + end);
    true
}

impl Feed {
    /// `bam_translate`
    fn translate(&mut self, rec: &mut Vec<u8>) {
        let tid = rec.tid();
        if tid >= 0
            && let Some(&t) = self.tbl.tid_trans.get(tid as usize)
        {
            rec[0..4].copy_from_slice(&t.to_le_bytes());
        }
        let mtid = rec.mtid();
        if mtid >= 0
            && let Some(&t) = self.tbl.tid_trans.get(mtid as usize)
        {
            rec[20..24].copy_from_slice(&t.to_le_bytes());
        }
        for (tag, is_rg) in [(*b"RG", true), (*b"PG", false)] {
            let aux = rec.aux();
            let base = rec.len() - aux.len();
            let Ok(Some(i)) = aux_get(aux, tag) else {
                continue;
            };
            let Some(val) = aux2z(&aux[i..]) else {
                continue;
            };
            let val = val.to_vec();
            let Some(end) = skip_aux(aux, i) else {
                continue;
            };
            let range = base + i - 2..base + end;
            let map = if is_rg {
                &mut self.tbl.rg
            } else {
                &mut self.tbl.pg
            };
            match map.get(&val) {
                Some(new) => {
                    let new = new.clone();
                    rec.drain(range);
                    if let Some(n) = new {
                        append_z(rec, tag, &n);
                    }
                }
                None => {
                    eprintln!(
                        "[bam_translate] {} tag \"{}\" on read \"{}\" encountered with no \
                         corresponding entry in header, tag lost. Unknown tags are only \
                         reported once per input file for each tag ID.",
                        if is_rg { "RG" } else { "PG" },
                        String::from_utf8_lossy(&val),
                        String::from_utf8_lossy(rec.qname())
                    );
                    map.insert(val, None);
                    rec.drain(range);
                }
            }
        }
    }

    fn fail(&self, e: ReadError) -> SortError {
        let msg = if self.first {
            format!("failed to read first record from \"{}\"", self.name)
        } else {
            format!("\"{}\" is truncated", self.name)
        };
        SortError::raw(e.0).then_sort(msg)
    }
}

impl Feed {
    /// `bam_merge_core2` reads each input's first record before it opens the output.
    fn prime(&mut self) -> Result<(), SortError> {
        let mut r = Vec::new();
        if self.next(&mut r)? {
            self.stash = Some(r);
        }
        Ok(())
    }
}

impl DynSource for Feed {
    fn next(&mut self, rec: &mut Vec<u8>) -> Result<bool, SortError> {
        if let Some(s) = self.stash.take() {
            *rec = s;
            return Ok(true);
        }
        loop {
            if self.at < self.buf.len() {
                let b = &self.buf[self.at..];
                let n = u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize;
                rec.clear();
                rec.extend_from_slice(&b[4..4 + n]);
                self.at += 4 + n;
                self.translate(rec);
                self.first = false;
                return Ok(true);
            }
            if self.done {
                return Ok(false);
            }
            match self.rx.recv() {
                Ok(Msg::Data(d)) => {
                    self.buf = d;
                    self.at = 0;
                }
                Ok(Msg::End) => {
                    self.done = true;
                    self.first = false;
                    return Ok(false);
                }
                Ok(Msg::Err(e)) => {
                    self.done = true;
                    return Err(self.fail(e));
                }
                Ok(Msg::Ready | Msg::IndexFail) | Err(_) => {
                    self.done = true;
                    return Err(self.fail(ReadError("[E::bam_read1] Truncated BAM record".into())));
                }
            }
        }
    }
}

/// The `RG` tag `-r` attaches: the input's file name without directory and `.bam` / `.sam` /
/// `.cram`.
fn rg_from_name(name: &str) -> Vec<u8> {
    let s = name.as_bytes();
    let mut l = s.len();
    if l > 4 && (s.ends_with(b".bam") || s.ends_with(b".sam")) {
        l -= 4;
    }
    if l > 5 && s[..l].ends_with(b".cram") {
        l -= 5;
    }
    let j = s[..l]
        .iter()
        .rposition(|&b| crate::io::is_path_sep(b))
        .map_or(0, |p| p + 1);
    s[j..l].to_vec()
}

/// Run `samtools merge` with `cfg`.
pub fn merge(cfg: &MergeConfig) -> Result<(), SortError> {
    let mut merged = MergedHeader::new(cfg.seed);

    // -h: the header to start from.
    if let Some(h) = &cfg.header_file {
        // samtools opens it with plain `sam_open`: no input options, so no reference and no
        // `@SQ` length sanitising.
        let mut hin = match Input::open(h, None, 1) {
            Ok((input, hdr)) if !input.is_unrecognised() => hdr,
            // `goto mem_fail`, which also prints "Out of memory".
            Ok(_) | Err(OpenError::Header) => {
                return Err(
                    SortError::sort(format!("couldn't read headers from \"{h}\""))
                        .then_sort("Out of memory"),
                );
            }
            Err(OpenError::Open(e)) => {
                return Err(SortError::sort(format!(
                    "cannot open \"{h}\": {}",
                    errno_text(&e)
                )));
            }
        };
        // `trans_tbl_init` looks the lines up through htslib's header records, built from the
        // reference list (`sam_hdr_fill_hrecs`): `@SQ` lengths the list corrects are rewritten.
        hin.sync_ln().map_err(|_| {
            SortError::sort(format!("couldn't read headers from \"{h}\""))
                .then_sort("Out of memory")
        })?;
        merged
            .add_header(&hin, cfg.combine_rg, cfg.combine_pg, true, None)
            .map_err(SortError::sort)?;
    }

    // Open every input and read its header (each on its own thread).
    struct Pending {
        hdr_rx: Receiver<Result<Header, OpenError>>,
        start_tx: SyncSender<Option<Query>>,
        rx: Receiver<Msg>,
    }
    let mut pending = Vec::new();
    // `-@` is one pool in samtools; here each input already inflates on its own thread, so
    // inputs get extra inflate workers only when there are fewer inputs than threads.
    let in_threads = (cfg.threads / cfg.inputs.len().max(1)).max(1);
    let gate = cfg.filter_expr.as_ref().map(|_| {
        std::sync::Arc::new(Gate {
            turn: std::sync::Mutex::new(0),
            cv: std::sync::Condvar::new(),
        })
    });
    for (i, path) in cfg.inputs.iter().enumerate() {
        let (hdr_tx, hdr_rx) = mpsc::sync_channel(1);
        let (start_tx, start_rx) = mpsc::sync_channel(1);
        let (tx, rx) = mpsc::sync_channel(4);
        let (p, idx, reference) = (
            path.clone(),
            cfg.index_files
                .as_ref()
                .map(|v| v[i].clone())
                .filter(|s| !s.is_empty()),
            cfg.reference.clone(),
        );
        let decode_md = cfg.decode_md;
        let filter_expr = cfg.filter_expr.clone();
        let turn = gate.as_ref().map(|g| Turn {
            gate: g.clone(),
            i,
            done: false,
        });
        std::thread::Builder::new()
            .name(format!("merge-in-{i}"))
            .spawn(move || {
                reader_thread(
                    p,
                    idx,
                    reference,
                    decode_md,
                    filter_expr,
                    turn,
                    in_threads,
                    hdr_tx,
                    start_rx,
                    tx,
                )
            })
            .map_err(|e| SortError::sort(format!("Out of memory: {e}")))?;
        pending.push(Pending {
            hdr_rx,
            start_tx,
            rx,
        });
    }
    let mut tbls = Vec::new();
    // The BED regions' references each input's header lacks (`hts_itr_regions` warns of them).
    let mut unknown_bed_refs: Vec<Vec<Vec<u8>>> = Vec::new();
    let mut reset_order = false;
    for (i, p) in pending.iter().enumerate() {
        let path = &cfg.inputs[i];
        let mut header = match p.hdr_rx.recv() {
            Ok(Ok(h)) => h,
            Ok(Err(OpenError::Open(e))) => {
                return Err(SortError::sort(format!(
                    "fail to open \"{path}\": {}",
                    errno_text(&e)
                )));
            }
            Ok(Err(OpenError::Header)) | Err(_) => {
                return Err(SortError::sort(format!(
                    "failed to read header from \"{path}\""
                )));
            }
        };
        // As for `-h`: a CRAM `@SQ` length the input reference sanitised, or a BAM text `LN`
        // that differs from its binary list, comes out as the list has it.
        header
            .sync_ln()
            .map_err(|_| SortError::sort(format!("failed to read header from \"{path}\"")))?;
        if let Some(list) = &cfg.bed_regions {
            let refs = header.parsed().reference_sequences();
            let mut unknown: Vec<Vec<u8>> = Vec::new();
            for r in list {
                if let Region::Ref { name, .. } = r
                    && !refs.contains_key(&name[..])
                    && !unknown.contains(name)
                {
                    unknown.push(name.clone());
                }
            }
            unknown_bed_refs.push(unknown);
        }
        let rg = cfg.attach_rg.then(|| rg_from_name(path));
        let tbl = merged
            .add_header(&header, cfg.combine_rg, cfg.combine_pg, true, rg.as_deref())
            .map_err(SortError::sort)?;
        if tbl.lost_coord_sort && cfg.order == SortOrder::Coordinate {
            eprintln!(
                "[bam_merge_core] Order of targets in file {path} caused coordinate sort to be lost"
            );
            reset_order = true;
        }
        tbls.push(tbl);
    }
    if !merged.have_hd() {
        eprintln!("[W::bam_merge_core2] No @HD tag found.");
    }
    let mut hout = merged.finish(reset_order).map_err(SortError::sort)?;

    // Regions.
    let query = if let Some(list) = &cfg.bed_regions {
        if list.is_empty() {
            return Err(SortError::raw(
                "[bam_merge_core2] Null or empty region list",
            ));
        }
        Some(Query::Multi(list.clone()))
    } else if let Some(reg) = &cfg.region {
        match region::parse(reg, &hout) {
            Ok(r) => Some(Query::Single(r)),
            Err(_) => {
                return Err(SortError::raw(format!(
                    "[bam_merge_core2] Badly formatted region or unknown reference name: \"{reg}\""
                )));
            }
        }
    } else {
        None
    };
    for p in &pending {
        let _ = p.start_tx.send(query.clone());
    }
    for (i, p) in pending.iter().enumerate() {
        match p.rx.recv() {
            Ok(Msg::Ready) => {
                // `sam_itr_regions` on this input's header: one warning per BED reference it
                // lacks (in BED order; htslib's list follows its hash table, the same for one).
                for name in unknown_bed_refs.get(i).into_iter().flatten() {
                    crate::hts_log::warning(
                        "hts_itr_regions",
                        format_args!(
                            "Region '{}' specifies an unknown reference name. Continue anyway",
                            String::from_utf8_lossy(name)
                        ),
                    );
                }
            }
            _ => {
                // `idx_find_and_load` logs why: no index file for this input.
                let ext = if cfg.inputs[i].ends_with(".cram") {
                    ".crai"
                } else {
                    ".bai"
                };
                let _ = crate::hts_log::find_index_logged(&cfg.inputs[i], None, ext);
                return Err(SortError::raw(format!(
                    "[bam_merge_core2] failed to load index for {}. Random alignment retrieval \
                     only works for indexed BAM or CRAM files.",
                    cfg.inputs[i]
                )));
            }
        }
    }
    let mut feeds: Vec<Feed> = pending
        .into_iter()
        .zip(tbls)
        .enumerate()
        .map(|(i, (p, tbl))| Feed {
            name: cfg.inputs[i].clone(),
            rx: p.rx,
            buf: Vec::new(),
            at: 0,
            done: false,
            first: true,
            tbl,
            stash: None,
        })
        .collect();
    for f in &mut feeds {
        f.prime()?;
    }

    // The output.
    let fnout = cfg.output.as_str();
    let failed_create = |e: &io::Error| {
        crate::hts_log::open_failed_io(fnout, e);
        SortError::sort(format!("failed to create \"{fnout}\": {}", errno_text(e)))
    };
    let (path, idx_name) = output_names(fnout);
    let out: crate::io::Output = if path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, io::stdout()))
    } else {
        match crate::io::create_file(path) {
            Ok(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
            Err(e) => return Err(failed_create(&e)),
        }
    };
    if let Some(cl) = &cfg.pg {
        hout.add_pg(cl).map_err(|_| {
            SortError::sort(format!(
                "failed to add PG line to the header of \"{fnout}\""
            ))
        })?;
    }
    let mut w = RecordWriter::open(
        out,
        cfg.out_kind,
        cfg.level,
        cfg.threads,
        cfg.cram.as_ref(),
        fnout,
    );
    if let Err(e) = w.write_header(&hout) {
        return Err(SortError::sort(format!(
            "failed to write header to \"{fnout}\": {}",
            errno_text(&e)
        )));
    }
    let mut index_file = None;
    if cfg.write_index {
        // auto_index: nothing to index into when writing to stdout (and no message).
        if fnout == "-" || fnout.is_empty() {
            let _ = w.finish();
            return Err(SortError::default());
        }
        let (name, min_shift) = match idx_name {
            Some(i) => {
                let ms = if i.len() >= 4 && i.ends_with(".bai") {
                    0
                } else {
                    14
                };
                (i, ms)
            }
            None if cfg.out_kind == OutKind::Cram => (format!("{path}.crai"), 14),
            None => (format!("{path}.csi"), 14),
        };
        if w.start_index_named(&hout, min_shift, &name).is_err() {
            let _ = w.finish();
            return Err(SortError::raw(format!(
                "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
            )));
        }
        index_file = Some(name);
    }
    let rg_names: Option<Vec<Vec<u8>>> = cfg
        .attach_rg
        .then(|| cfg.inputs.iter().map(|n| rg_from_name(n)).collect());

    let written = match cfg.order {
        SortOrder::Coordinate => drive(
            &Coordinate,
            feeds,
            &mut w,
            &hout,
            fnout,
            rg_names.as_deref(),
        ),
        SortOrder::QueryName { natural } => drive(
            &QueryName { natural },
            feeds,
            &mut w,
            &hout,
            fnout,
            rg_names.as_deref(),
        ),
        SortOrder::Tag {
            tag,
            by_name,
            natural,
        } => drive(
            &ByTag {
                tag,
                by_name,
                natural,
            },
            feeds,
            &mut w,
            &hout,
            fnout,
            rg_names.as_deref(),
        ),
        SortOrder::TemplateCoordinate => match TemplateCoordinate::new(hout.text()) {
            Ok(o) => drive(&o, feeds, &mut w, &hout, fnout, rg_names.as_deref()),
            Err(()) => Err(SortError::sort("Out of memory")),
        },
    };
    if let Err(e) = written {
        let _ = w.finish();
        return Err(e);
    }
    let index = w.finish().map_err(|e| {
        SortError::sort(format!(
            "error closing output file \"{fnout}\": {}",
            errno_text(&e)
        ))
    })?;
    if let (Some(name), Some(index)) = (index_file, index) {
        let idx = index.map_err(|m| SortError::sort(format!("writing index failed: {m}")))?;
        let raw = idx.serialize();
        let bytes = match idx.format() {
            IdxFormat::Bai => raw,
            IdxFormat::Csi => crate::index::bgzf_compress(&raw)
                .map_err(|e| SortError::sort(format!("writing index failed: {e}")))?,
        };
        if let Err(e) =
            crate::io::create_file(&name).and_then(|mut f| io::Write::write_all(&mut f, &bytes))
        {
            return Err(SortError(vec![
                Diag::Raw(format!(
                    "[E::hts_idx_save_core] Failed to save index \"{name}\""
                )),
                Diag::Sort(format!("writing index failed: {}", errno_text(&e))),
            ]));
        }
    }
    Ok(())
}

/// The merge proper: the k-way merge of `feeds` into `w`.
fn drive<O: Order>(
    o: &O,
    feeds: Vec<Feed>,
    w: &mut RecordWriter,
    header: &Header,
    fnout: &str,
    rg_names: Option<&[Vec<u8>]>,
) -> Result<(), SortError> {
    let arena = Arena::default();
    let srcs = feeds
        .into_iter()
        .map(|f| Source::Dyn {
            reader: Box::new(f),
            rec: Vec::new(),
            key: None,
        })
        .collect();
    let merger = Merger::new(o, &arena, srcs);
    let mut scratch = Vec::new();
    merger.run_with_src(|src, rec| {
        let bytes: &[u8] = match rg_names {
            Some(names) => {
                scratch.clear();
                scratch.extend_from_slice(rec);
                aux_del(&mut scratch, *b"RG");
                append_z(&mut scratch, *b"RG", &names[src]);
                &scratch
            }
            None => rec,
        };
        w.write_record(header, bytes).map_err(|e| {
            match e.get_ref().and_then(|x| x.downcast_ref::<IndexPushError>()) {
                Some(IndexPushError(m)) => SortError::raw(m.clone()).then_sort(format!(
                    "failed writing to \"{fnout}\": No such file or directory"
                )),
                None => {
                    SortError::sort(format!("failed writing to \"{fnout}\": {}", errno_text(&e)))
                }
            }
        })
    })
}

/// Fuzz entry (see `fuzzing::fuzz_merge`): merge two arbitrary header texts, then run records
/// through `bam_translate` and the `RG` / `PG` aux edits.
pub(super) fn fuzz_translate(texts: [&[u8]; 2], flags: u8, seed: i64, recs: Vec<Vec<u8>>) {
    let mut merged = MergedHeader::new(seed);
    let mut tbls = Vec::new();
    for t in texts.iter() {
        let Ok(h) = Header::from_text(t.to_vec()) else {
            continue;
        };
        let rg = (flags & 8 != 0).then(|| rg_from_name("dir/a.sam.bam"));
        match merged.add_header(
            &h,
            flags & 1 != 0,
            flags & 2 != 0,
            flags & 4 != 0,
            rg.as_deref(),
        ) {
            Ok(t) => tbls.push(t),
            Err(_) => return,
        }
    }
    let _ = merged.finish(flags & 16 != 0);
    for tbl in tbls {
        let (_tx, rx) = mpsc::sync_channel(1);
        let mut feed = Feed {
            name: String::new(),
            rx,
            buf: Vec::new(),
            at: 0,
            done: true,
            first: true,
            tbl,
            stash: None,
        };
        for r in &recs {
            let mut r = r.clone();
            feed.translate(&mut r);
            let _ = aux_del(&mut r, *b"RG");
            append_z(&mut r, *b"RG", b"x");
            let _ = rg_from_name(&String::from_utf8_lossy(r.qname()));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rg_names() {
        assert_eq!(rg_from_name("a/b/c.bam"), b"c");
        assert_eq!(rg_from_name("c.sam"), b"c");
        assert_eq!(rg_from_name("x.cram"), b"x");
        assert_eq!(rg_from_name("x.sam.gz"), b"x.sam.gz");
        assert_eq!(rg_from_name(".bam"), b".bam");
        assert_eq!(rg_from_name("d/"), b"");
    }
}
