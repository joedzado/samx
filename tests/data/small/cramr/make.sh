#!/bin/sh
# Rebuild the samtools-written CRAM fixtures for samx's CRAM reader (tests/cases/cram_read.toml
# and the CRAM cases in view.toml) with the reference image. in.sam / pos0.sam / noseq.sam and
# ref.fa are hand-made inputs:
#   in.sam     pairs with MD/NM stored, absent, wrong or NM only; a 0-length insertion; reads
#              over Ns and a soft-masked stretch of the reference; a 3-read TC:i:3 template;
#              unmapped reads without SEQ at the end
#   pos0.sam   unmapped reads placed at POS 0 (slice alignment start 0)
#   noseq.sam  unmapped reads without SEQ only (no BA series)
#   scripts/hx 'sh tests/data/small/cramr/make.sh'  (then copy tests/data/small/cramr/ back)
set -eu
cd "$(dirname "$0")"
docker run --rm --network=none -v "$PWD:/d" samx-reference:1.25 sh -c '
  set -eu
  cd /d
  samtools faidx ref.fa
  V="samtools view --no-PG -C"
  $V -T ref.fa -O cram,remove_ur=1 -o ext.cram in.sam
  $V -T ref.fa -O cram,embed_ref=1 -o embed1.cram in.sam
  $V -T ref.fa -O cram,embed_ref=2 -o embed2.cram in.sam
  $V -O cram,no_ref=1 -o noref.cram in.sam
  $V -o auto.cram in.sam 2>/dev/null
  $V -T ref.fa -O cram,embed_ref=1,lossy_names=1 -o lossy.cram in.sam
  $V -T ref.fa -O cram,no_ref=1,lossy_names=1,seqs_per_slice=7 -o lossy-small.cram in.sam
  $V -o noseq.cram noseq.sam 2>/dev/null
  $V -o pos0.cram pos0.sam 2>/dev/null
  $V -T ref.fa -O cram,remove_ur=1 -o pos0-ext.cram pos0.sam
  samtools index embed2.cram
'
# a.bed (hand-made): ampliconclip primers for in.sam. CRAM 4.0 files: make_v40.sh.
ls -l *.cram
