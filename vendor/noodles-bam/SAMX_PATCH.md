# samx patches to noodles-bam 0.100.0

Vendored via `[patch.crates-io]`. Each patch is an upstream candidate (contacting upstream needs
Ravi's OK).

1. Hex (`H`) aux values: the encoder accepts any even-length value, like htslib, instead of only
   upper-case hex digits (`record/codec/encoder/data/field/value/hex.rs`,
   `record/codec/encoder/data/typed_map_encoded/field.rs`). Found by `view_core`
   `htslib-auxf_values.sam-bam` (`H1:H:dead00beef`).
2. CIGAR op `B`: encode/decode `Kind::Back` as code 9 (see the noodles-sam patch).
3. Duplicate aux tags are kept when decoding (`Data::push` from the noodles-sam patch).
4. `record::codec::decoder::decode` is public: samx reads BAM records itself (a port of htslib
   `bam_read1`, with its validation and fix-ups) and decodes the bytes into a `RecordBuf`.
5. `d` (double) aux values (see the noodles-sam patch): decoded and encoded as an 8-byte
   little-endian double, as htslib stores them.
