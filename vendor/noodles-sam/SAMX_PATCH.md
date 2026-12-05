# samx patch of noodles-sam 0.95.0

Pristine crates.io source except the changes listed here. Each is an upstream candidate; contacting
upstream (zaeleus/noodles) needs Ravi's OK. Drop this vendor copy once fixed upstream.

1. `H` (hex) aux values: reader (`io/reader/record_buf/data/field/value.rs`) and SAM writer
   (`io/writer/record/data/field/value/hex.rs`) accept any even-length value, like htslib
   `sam_parse1`; noodles required `[0-9A-F]` pairs and rejected e.g. `H1:H:dead00beef` in
   `htslib/auxf#values.sam`. (The spec regex is uppercase-only; htslib is lenient.)
2. SAM writer tag check (`io/writer/record/data/field/tag.rs`): any two-byte tag is written, like
   htslib; noodles required `[A-Za-z][A-Za-z0-9]` (`A!:A:!` in `htslib/auxf#values.sam`).
3. SAM reader aux types (`io/reader/record_buf/data/field/ty.rs`): `a`/`c`/`C` read as characters
   and `I` as an integer, like htslib `sam_parse1` (`AS:I:50` in `samtools/test_input_1_d.sam`).
4. CIGAR op `B` (htslib `BAM_CBACK` = 9): new `Kind::Back`, parsed and written as `B`, decoded from
   BAM code 9 in `cigar_ref.rs`; consumes neither read nor reference (htslib `bam_cigar_type` 0).
   Found by `view_core` `samtools-view.003.sam`. Needs the matching noodles-bam and noodles-cram
   patches.
5. Unknown RNAME/RNEXT in SAM input (`io/reader/record_buf.rs`): when the header has `@SQ` lines,
   an unknown RNAME sets UNMAP and no reference, an unknown RNEXT becomes `*`, each with htslib's
   `sam_parse1` warning, instead of failing the record.
6. Duplicate aux tags are kept (`Data::push`, used by the SAM reader instead of `insert`), as
   htslib keeps them.
7. `Data::shift_remove` (`alignment/record_buf/data.rs`): order-preserving removal of one field
   (noodles' `remove` swaps in the last field), for htslib-ordered tag edits.
