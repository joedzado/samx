#!/bin/sh
# Regenerate the CRAM fixtures for the `view -c` cases (minimal decoding). Run in the reference
# image from tests/data/small:
#   docker run --rm -v "$PWD:/d" -w /d samx-reference:1.25 sh view_review/make_count_cram.sh
# Same reads in several CRAM layouts, so the "which series can be skipped" analysis sees
# different codecs (CRAM 3.0 rANS/gzip, 3.1 rANS Nx16/tok3, archive fqzcomp/arith, embedded
# reference, no reference) and shared or core-bit encodings.
set -eu
o=view_review
src=htslib/ce#1000.sam
ref=htslib/ce.fa
samtools view -C -T $ref --no-PG -O cram,version=3.0 -o $o/count_v30.cram $src
samtools view -C -T $ref --no-PG -O cram,version=3.1 -o $o/count_v31.cram $src
samtools view -C -T $ref --no-PG -O cram,version=3.1,archive,use_fqz=1,use_arith=1 -o $o/count_archive.cram $src
samtools view -C -T $ref --no-PG -O cram,version=3.0,fast,seqs_per_slice=100 -o $o/count_fast.cram $src
samtools view -C -T $ref --no-PG -O cram,embed_ref=1 -o $o/count_embed.cram $src
samtools view -C --no-PG -O cram,no_ref=1 -o $o/count_noref.cram $src
samtools view -C -T htslib/xx.fa --no-PG -O cram,version=3.1 -o $o/count_pair.cram htslib/xx#pair.sam
samtools index $o/count_v31.cram
