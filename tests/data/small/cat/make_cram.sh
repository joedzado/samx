#!/bin/sh
# Rebuild the CRAM fixtures of `samx cat` CRAM output (cat.toml "cram-*" cases) with the reference
# samtools image. Run on helium from the repo root: scripts/hx 'sh tests/data/small/cat/make_cram.sh'
# (then copy the *_nr.cram* and *_er.cram files back; hx only syncs tests/expected/ and metrics/).
# All are written with no_ref=1, so they (and what cat writes from them) decode without a
# reference: the harness decodes CRAM outputs with a plain `samtools view`.
#   multi_nr.cram  big1 (one @RG, L1): one slice per container, 100 reads each, indexed
#   a_nr.cram      ../merge/a.sam (three @RG, unmapped reads at the end): 20 reads per container, indexed
#   big2_er.cram   big2 (one @RG, L2), e_er.cram ../merge/e.sam (one @RG, E1, not on every read),
#   multi_er.cram  big1: embed_ref=1 (the reference in each slice), for RG renumbering: samtools
#                  rewrites the compression header there and drops no_ref's "reference not
#                  required" flag, so its output from no_ref inputs cannot be decoded
#   mref_nr.cram   ../merge/a.sam in one multi-reference container, indexed
#   v30_nr.cram    ../merge/b.sam as CRAM 3.0
set -eu
cd "$(dirname "$0")"
T=$(mktemp -d "${TMPDIR:-/tmp}/samx-catcram.XXXXXX")
python3 gen.py sam "$T"
cp "$T/big1.sam" "$T/big2.sam" .
docker run --rm --network=none -v "$PWD/..:/d" samx-reference:1.25 sh -c '
  set -eu
  cd /d/cat
  o="--no-PG -C --output-fmt-option no_ref=1"
  samtools view $o --output-fmt-option seqs_per_slice=100 \
      --output-fmt-option slices_per_container=1 -o multi_nr.cram big1.sam
  samtools index multi_nr.cram
  samtools view $o --output-fmt-option seqs_per_slice=20 \
      --output-fmt-option slices_per_container=1 -o a_nr.cram ../merge/a.sam
  samtools index a_nr.cram
  e="--no-PG -C -T ../merge/ref.fa --output-fmt-option embed_ref=1"
  samtools view $e -o big2_er.cram big2.sam
  samtools view $e -o e_er.cram ../merge/e.sam
  samtools view $e --output-fmt-option seqs_per_slice=100 \
      --output-fmt-option slices_per_container=1 -o multi_er.cram big1.sam
  samtools view $o --output-fmt-option multi_seq_per_slice=1 -o mref_nr.cram ../merge/a.sam
  samtools index mref_nr.cram
  samtools view $o --output-fmt-option version=3.0 -o v30_nr.cram ../merge/b.sam
  rm -f big1.sam big2.sam
'
rm -rf "$T"
ls -l ./*_nr.cram* ./*_er.cram
