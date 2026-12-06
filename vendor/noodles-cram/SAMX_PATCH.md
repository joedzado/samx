# samx patch of noodles-cram 0.104.0

Pristine crates.io source except the changes listed here. Each is an upstream candidate; contacting
upstream (zaeleus/noodles) needs Ravi's OK. Drop this vendor copy once fixed upstream.

1. `src/record/quality_scores.rs`: `MISSING` is `0xff`, not `0`. When a CRAM record's quality
   scores aren't stored, htslib fills them with 0xFF (BAM's "missing"), and SAM output shows `*`.
   noodles filled them with 0, which prints as `!!!…`. Found by view case `cram-in-header`
   (`htslib/ce#5b_java.cram`).
2. `src/io/reader/container/slice.rs` (`get_or_insert_reference_sequence`): missing reference
   sequence / bad reference ID return `io::Error` instead of panicking. Found by fuzzing
   (`read_alignment` on the seed `samtools/test_input_1_a.cram` without `-T`). The same for the
   single-reference slice path and a missing embedded-reference block.
3. `src/io/reader/container/slice.rs`: multi-reference slices only fetch reference sequences when
   the compression header's `RR` (external reference required) flag is set, as htslib does.
   `samtools/test_input_1_a.cram` decodes without a reference in samtools but failed in noodles.
4. `Kind::Back` (noodles-sam patch) is skipped when converting a record for CRAM writing; CRAM has no
   feature for it and samx does not write CRAM.
5. Bounded allocations from untrusted lengths (fuzz `read_alignment` slow unit: 1.6 GB RSS from a
   1.3 KB file): container bodies grow with the bytes actually read; slice record vectors reserve
   at most 65536 up front; gzip blocks whose declared uncompressed size exceeds DEFLATE's maximum
   expansion are rejected.
6. `src/io/reader/query/records.rs`: the query iterator moves each record out instead of cloning
   it (performance only).
7. `src/codecs/rans_nx16/decode*.rs`: order-0/order-1 rANS Nx16 decoding looks symbols up in a
   frequency -> symbol table (as htslib does) instead of scanning the alphabet per symbol; a unit
   test checks the table against the scan (performance only: this scan was ~30% of CRAM 3.1
   decode time).
8. Minimal decoding, like htslib's `CRAM_OPT_REQUIRED_FIELDS` without QNAME/SEQ/QUAL/AUX
   (`samtools view -c`): `Reader::set_minimal_decoding` (`src/io/reader.rs`, `minimal.rs`,
   `records.rs`, `query.rs`). `slice/reader/skip.rs` works out from the compression header which
   series groups (names; bases; quality scores; tag values) can be skipped: a group is skipped only
   if none of its codecs reads core-block bits and none of its external blocks is shared with a
   series that is still read. Those blocks are left compressed (`Slice::decode_blocks_except`),
   the slice reader returns empty values for the skipped series, and no reference sequence is
   fetched (`Slice::records_with` without a repository). Records carry flags, reference IDs,
   positions, CIGAR, MAPQ and mate fields only. Insertion and soft-clip bases are always read
   (their lengths set the alignment span).
9. Records without `RecordBuf` (performance only): `Reader::for_each_record` and
   `Query::for_each_record` pass each decoded `Record` to a callback instead of converting it
   (`io/reader.rs`, `io/reader/records.rs` `visit_container`, `io/reader/query.rs`; minimal
   decoding's `for_each_record` callback can stop early). `Record::encode_bam`
   (`src/record/bam.rs`) writes a record's BAM bytes straight from the CRAM fields: the same
   CIGAR, sequence, qualities and tag order as `RecordBuf::try_from_alignment_record` followed by
   noodles-bam's encoder, with errors instead of panics for a missing reference or a read past
   its end. samx applies htslib's CRAM decode fix-ups to the bytes (`samx-core/src/raw/cram.rs`).
10. `src/codecs/gzip.rs`: gzip blocks are inflated with libdeflate 1.14 (`libdeflate-sys`
    =0.11.0, the version samx already links), falling back to flate2 on any failure, so accepted
    inputs and errors are unchanged (performance only: zlib-rs was ~8% of CRAM region decoding).
11. `src/codecs/rans_nx16/decode/{fast,order_0,order_1}.rs`: htslib-style decode tables. One
    entry per (context, frequency slot) holds the symbol, its frequency and the slot's offset
    from the cumulative frequency, so each symbol is one table lookup (the 256x256 frequency
    arrays were cache-unfriendly). Tables are built only when every entry fits (u16 frequency and
    offset, slot >= cumulative frequency); otherwise decoding takes the previous code path. The
    state arithmetic equals the original modulo 2^32 (performance only). Order 1 parses each
    context's frequencies straight into these tables and decodes with the state count fixed at
    compile time for 4 and 32 states. `rle.rs` decodes by index over slices instead of
    `io::Read`, with the same end-of-input error.
12. `src/codecs/name_tokenizer/decode.rs`: name digits are written without `write!` (performance
    only; a unit test checks the output against `format!`).
13. `src/codecs/rans_nx16/decode.rs`: `read_alphabet` returns `InvalidData` when a symbol run
    goes past 255 (htslib `decode_alphabet` fails there) instead of overflowing `u8` (a panic with
    overflow checks; found by the `cram_raw` fuzz target).
14. `src/io/reader.rs`, `src/io/reader/{records,query}.rs`: `visit_container_with` (decode one
    container's records given the reference repository and minimal flag, without a reader),
    `Reader::reference_sequence_repository`, `index_record_intersects` and `record_intersects`
    (query's `intersects`) are public, so samx can read containers in order and decode them on
    worker threads with the same filters (API only; decoding is unchanged).
15. `src/codecs/rans_nx16/decode/{fast,order_0,order_1,stripe}.rs`: order 0 decodes with the
    state count fixed at compile time (4 and 32); the order-0/1 loops check once per round of
    states that enough input remains and then read renormalization bytes without bounds checks
    (the checked path, with the same end-of-input error, runs otherwise); 4-way striped data is
    transposed without per-byte bounds checks when the chunk lengths are the expected ones
    (performance only; a unit test compares it with the original transpose). Order-1 context tables are filled
    one symbol run at a time (`push_context`, the same entries; a unit test compares the two).
16. `src/io/reader/num/{itf8,vlq}.rs`: `read_itf8_slice` / `read_uint7_slice` return one-byte
    values straight from the slice and fall back to `read_itf8` / `read_uint7` otherwise (same
    results and errors); used for external integer series and RLE run lengths (performance only).
17. `src/record/bam.rs`: tag values are written as BAM bytes straight from the CRAM value
    (scalars, strings, hex; arrays still go through `SamValue`), with the same type codes,
    validation and errors as `ty::encode` + `write_value` (a unit test compares the two).
18. `src/codecs/aac/model.rs`: `Model::decode` returns `InvalidData` when the decoded frequency
    lies past every symbol (corrupt data; htslib's `decodeSymbol` fails there) instead of
    indexing past the table (a panic; found by the `cram_raw` fuzz target).
19. `src/io/reader/container/slice.rs`: `records_with` sizes the tag and feature lists from the
    previous slice decoded on the same thread (its entries per record plus a quarter, at most
    twice its total) instead of one entry per record, so they rarely regrow (performance only).
20. `src/io/reader/container/slice/records.rs`, `src/io/reader/{minimal,records}.rs`:
    `Records::for_each_consume` visits a slice's records in order and drops each one right after
    its callback, instead of in a second pass over the whole slice when it is dropped (fewer cache
    misses; same records, order and early-stop behaviour). Used by `visit_container_with` and
    the minimal `for_each_record`.
21. `src/io/reader/container/slice.rs`: with minimal decoding (read names skipped), records
    without a stored name keep none instead of getting a generated one (nothing reads it; minimal
    records carry no name). `src/record/bam.rs`: `encode_bam` writes the 32 fixed-size BAM bytes
    in one step (performance only).
22. `src/codecs/rans_nx16/decode/fast.rs`: `step_unchecked` (the order-0/1 fast loops)
    renormalizes without a branch: the next two bytes are read either way and kept only when the
    state is below 2^15 (`select_unpredictable`); same states, same bytes consumed (performance
    only: the data-dependent branch mispredicted often; 2M-read CRAM 3.1 to SAM ~15% faster).
23. Core-only decoding (upstream candidate; off by default): `Reader::for_each_record_core`
    (`src/io/reader.rs`), `minimal::for_each_record_with(.., core_only, ..)` and
    `skip::minimal(.., core_only)` (`slice/reader/skip.rs`). Like minimal decoding, but the
    feature series (FN, FC, FP, DL, RS, PD, HC, IN, SC) and the tag set ids (TL) are left unread
    too, under the same safety rule (no core-block bits, no external block shared with a series
    still read); their blocks stay compressed. Records carry flags, reference ids, MAPQ and mate
    fields only (no CIGAR; the alignment span is the read length). The features are left unread only
    when the bases and quality score series they also read (BA, BS, BB, QS, QQ) are unread too. For callers that count records by flag, reference
    and MAPQ (`samtools flagstat`/`idxstats`). Every other caller decodes exactly as before.
44. Codec length checks (htslib's, instead of panics on crafted blocks):
    `src/codecs/rans_nx16/decode.rs`, `src/codecs/aac/decode.rs`: a CAT (uncompressed) block
    shorter than its stored size is `InvalidData` (checked before allocating the output); a
    longer one is cut to that size. `src/codecs/fqzcomp/decode.rs`: a record length of 0 or
    past the remaining output, a duplicate record longer than the output so far, and a
    selector past the parameter blocks are `InvalidData`; a quality symbol past the stored
    quality map decodes as 255 (htslib's `INT_MAX` entries). `src/codecs/fqzcomp/parameters.rs`:
    `read_array` is htslib's (the first run reads no copy count, as both encoders write it; the
    run table is bounded; malformed tables are errors).
45. Codec sweep (overflow and unchecked indexing on crafted blocks; htslib's checks, or htslib's
    wrapping `uint32_t` arithmetic where it relies on it):
    - rANS Nx16 (`src/codecs/rans_nx16/decode*.rs`): `state_step` wraps; frequency sums wrap (as
      htslib's `int` sums) and, after `normalise_freq_shift`, every order-0 table and every
      non-empty order-1 context must add up to exactly `1 << bits` (htslib's check; malformed
      tables used to overflow the state arithmetic); initial states below `RANS_BYTE_L` are
      errors; outputs, compressed order-1 tables and RLE contexts of `INT_MAX` bytes or more are
      errors; a bit-packed value past the stored symbols decodes as 0 (htslib's zero-filled map);
      a striped sub-stream longer than its share is cut.
    - rANS 4x8 (`src/codecs/rans_4x8/decode*.rs`): `state_step` wraps; symbol runs past 255 are
      errors; an order-1 symbol without a context decodes with an empty one (htslib's
      zero-filled tables); outputs of `INT_MAX` bytes or more are errors.
    - Arithmetic coding (`src/codecs/aac/*`): `RC_Decode`'s arithmetic wraps; outputs of
      `INT_MAX` bytes or more are errors; a striped sub-stream longer than its share is cut.
    - fqzcomp: outputs past `INT_MAX` are errors. tok3 (`src/codecs/name_tokenizer/decode*`):
      sizes of `INT_MAX - 1024` or more, and name counts past the size, are errors; at most 64Ki
      names are reserved up front.
    - `codecs::samx::decode(method, src, size)` runs one codec on one block (API only, for
      codec-level fuzzing and the `fuzz/regressions/cram_codecs` tests).
46. `src/io/reader/container.rs`: a landmark past the container body (or slice landmarks out of
    order) is `InvalidData` instead of a slice-index panic in `compression_header` / `slices`.
47. `src/io/reader/container/slice.rs` (`decode_blocks_except`): a slice header with no blocks is
    `InvalidData` instead of a subtract-with-overflow panic; the external-block reservation is
    bounded (the count comes from the data).
