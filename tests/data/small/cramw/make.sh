#!/bin/sh
# Rebuild the samtools-written CRAM fixtures (tests/cases/cram_xread.toml) with the reference
# image: the same encodings as make_samx.sh, written by samtools, for samx to read.
#   scripts/hx 'sh tests/data/small/cramw/make.sh'  (then copy tests/data/small/cramw/ back)
set -eu
cd "$(dirname "$0")/.."
docker run --rm --network=none -v "$PWD:/d" samx-reference:1.25 sh -c '
  set -eu
  cd /d/cramw
  S=../sort; F=../fixmate
  samtools view --no-PG -C -T $S/ref.fa -O cram,remove_ur=1 --write-index -o ref.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -T $S/ref.fa -O cram,archive,remove_ur=1 --write-index -o archive.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -O cram,multi_seq_per_slice=1,seqs_per_slice=60 --write-index -o multi.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -O cram,lossy_names=1 -o lossy.samtools.cram $F/pairs.bam
  # CRAM 2.0 / 2.1 / 1.0 (header only: htslib 1.25 cannot write CRAM 1 records), and files
  # without their EOF container (truncated).
  samtools view --no-PG -C -T $S/ref.fa -O cram,version=2.0,remove_ur=1 --write-index -o v20.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -T $S/ref.fa -O cram,version=2.1,remove_ur=1 --write-index -o v21.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -O cram,version=2.1,no_ref=1 -o v21noref.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -C -O cram,version=2.1,multi_seq_per_slice=1,seqs_per_slice=60 --write-index -o v21multi.samtools.cram $S/mixed.samtools.bam
  samtools view --no-PG -H -C -O cram,version=1.0 -o v10.samtools.cram $S/mixed.samtools.bam
  head -c $(( $(stat -c %s ref.samtools.cram) - 38 )) ref.samtools.cram > trunc.samtools.cram
  head -c $(( $(stat -c %s v21.samtools.cram) - 30 )) v21.samtools.cram > v21trunc.samtools.cram
'
ls -l cramw/*.samtools.*
