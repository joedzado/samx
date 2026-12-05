#!/bin/sh
# Rebuild the samx-written CRAM cross-read fixtures (tests/cases/cram_xread.toml): CRAM files and
# on-the-fly .crai indexes written by samx-core's CRAM encoder. Run on helium from the repo root:
#   scripts/hx 'cargo build -q --release && SAMX=$CARGO_TARGET_DIR/release/samx sh tests/data/small/cramw/make_samx.sh'
# then copy tests/data/small/cramw/ back (hx only syncs tests/expected/ and metrics/).
# Reference-based files drop UR (remove_ur) so they read the same wherever the repo is; the cases
# pass -T.
set -eu
cd "$(dirname "$0")"
B=${SAMX:-$CARGO_TARGET_DIR/debug/samx}
S=../sort; F=../fixmate
"$B" view --no-PG -C --write-index -o auto.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -T $S/ref.fa -O cram,remove_ur=1 --write-index -o ref.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -T $S/ref.fa -O cram,version=3.0,remove_ur=1,seqs_per_slice=50 --write-index -o v30.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -T $S/ref.fa -O cram,archive,remove_ur=1 --write-index -o archive.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -O cram,no_ref,seqs_per_slice=30 --write-index -o noref.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -O cram,multi_seq_per_slice=1,seqs_per_slice=60 --write-index -o multi.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -o unsorted.samx.cram $S/mixed.bam
"$B" view --no-PG -C -O cram,lossy_names=1 -o lossy.samx.cram $F/pairs.bam
"$B" sort --no-PG -O cram --write-index -o sort.samx.cram $S/mixed.bam
"$B" view --no-PG -C -T $S/ref.fa -O cram,version=2.1,remove_ur=1 --write-index -o v21.samx.cram $S/mixed.samtools.bam
"$B" view --no-PG -C -O cram,version=2.0,no_ref=1,seqs_per_slice=30 --write-index -o v20noref.samx.cram $S/mixed.samtools.bam
"$B" sort --no-PG -O cram,version=2.1 --write-index -o v21sort.samx.cram $S/mixed.bam
ls -l ./*.samx.*
