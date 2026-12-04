# samx patch of noodles-cram 0.104.0

Pristine crates.io source except the changes listed here. Each is an upstream candidate; contacting
upstream (zaeleus/noodles) needs Ravi's OK. Drop this vendor copy once fixed upstream.

1. `src/record/quality_scores.rs`: `MISSING` is `0xff`, not `0`. When a CRAM record's quality
   scores aren't stored, htslib fills them with 0xFF (BAM's "missing"), and SAM output shows `*`.
   noodles filled them with 0, which prints as `!!!…`. Found by view case `cram-in-header`
   (`htslib/ce#5b_java.cram`).
2. `src/io/reader/container/slice.rs` (`get_or_insert_reference_sequence`): missing reference
   sequence / bad reference ID return `io::Error` instead of panicking. Found by fuzzing
   (`read_alignment` on the seed `samtools/test_input_1_a.cram` without `-T`).
