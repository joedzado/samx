# samx patches to noodles-bam 0.100.0

Vendored via `[patch.crates-io]`. Each patch is an upstream candidate (contacting upstream needs
Ravi's OK).

1. Hex (`H`) aux values: the encoder accepts any even-length value, like htslib, instead of only
   upper-case hex digits (`record/codec/encoder/data/field/value/hex.rs`,
   `record/codec/encoder/data/typed_map_encoded/field.rs`). Found by `view_core`
   `htslib-auxf_values.sam-bam` (`H1:H:dead00beef`).
2. CIGAR op `B`: encode/decode `Kind::Back` as code 9 (see the noodles-sam patch).
3. Duplicate aux tags are kept when decoding (`Data::push` from the noodles-sam patch).
