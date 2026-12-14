//! htslib's FASTQ/FASTA reader and writer (`samx_core::fastq`) on arbitrary text: must never panic.
//! Input layout: the first byte picks the format (bit 0: FASTA), plain or BGZF-style line
//! handling (bit 1) and the input options (bits 2 to 6: casava, all aux tags, UMI, name2, barcode
//! tag); the rest is the file. Every record read is formatted back as FASTQ and FASTA.
#![no_main]

use libfuzzer_sys::fuzz_target;
use samx_core::fastq::{Kind, Opts, Reader, detect, format_record};

fuzz_target!(|data: &[u8]| {
    let Some((&bits, body)) = data.split_first() else {
        return;
    };
    let _ = detect(body);
    let kind = if bits & 1 != 0 {
        Kind::Fasta
    } else {
        Kind::Fastq
    };
    let mut r = Reader::new(body, kind, bits & 2 != 0);
    let o = r.opts_mut();
    if bits & 4 != 0 {
        let _ = o.apply("fastq_casava", "1");
    }
    if bits & 8 != 0 {
        let _ = o.apply("fastq_aux", "1");
    }
    if bits & 16 != 0 {
        let _ = o.apply("fastq_umi", "1");
    }
    if bits & 32 != 0 {
        let _ = o.apply("fastq_name2", "1");
    }
    if bits & 64 != 0 {
        let _ = o.apply("fastq_barcode", "XB");
    }
    let mut out_opts = Opts::default();
    let _ = out_opts.apply("fastq_aux", "1");
    let mut rec = Vec::new();
    let mut out = Vec::new();
    for _ in 0..10_000 {
        match r.read(&mut rec) {
            Ok(true) => {}
            _ => break,
        }
        out.clear();
        let _ = format_record(&out_opts, Kind::Fastq, &rec, &mut out);
        let _ = format_record(&Opts::default(), Kind::Fasta, &rec, &mut out);
    }
});
