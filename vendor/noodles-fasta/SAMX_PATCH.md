# samx patch of noodles-fasta 0.70.0

Pristine crates.io source except the changes listed here. Each is an upstream candidate; contacting
upstream (zaeleus/noodles) needs Ravi's OK. Drop this vendor copy once fixed upstream.

1. `src/repository.rs`, `src/repository/adapter.rs`, `src/record.rs`: `Repository::get_range`
   loads a range of a sequence as htslib's `cram_get_ref` does: the whole sequence (cached) when
   it is cached already or the range covers at least half of it, otherwise only the range (not
   cached), through the new optional `Adapter::length` / `Adapter::get_range` (default: not
   available, so the whole sequence). For samx's CRAM reader, which needs only each slice's span
   (a 10,000-read slice spans a few kb of a 64 Mb chromosome). `Repository::get` moves the
   adapter's sequence into the cache (`Record::into_sequence`) instead of copying it.
